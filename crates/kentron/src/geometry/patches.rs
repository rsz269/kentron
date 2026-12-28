//! B-spline curves as Bézier segments and surfaces as grids of Bézier patches, for fast
//! evaluation: made once per curve or surface (by inserting knots until every break has the
//! degree's multiplicity) and shared by its clones, they spare each evaluation the knot
//! search and the basis recurrences.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, OnceLock};

use super::bspline::KnotVector;
use crate::math::{Point, Vector};

/// `acc[0..C] += scale * v[0..C]` using NEON (`aarch64`) or SSE2 (`x86_64`) without FMA so
/// rounding matches scalar arithmetic bit-for-bit.
#[inline(always)]
fn mul_add_c<const C: usize>(acc: &mut [f64; 4], scale: f64, v: &[f64]) {
    debug_assert!(v.len() >= C);
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is mandatory on all aarch64 targets; C is 3 or 4 and v.len() >= C.
        unsafe {
            use std::arch::aarch64::*;
            let s = vdupq_n_f64(scale);
            let a0 = vld1q_f64(acc.as_ptr());
            let v0 = vld1q_f64(v.as_ptr());
            vst1q_f64(acc.as_mut_ptr(), vaddq_f64(a0, vmulq_f64(s, v0)));
            if C == 4 {
                let a1 = vld1q_f64(acc.as_ptr().add(2));
                let v1 = vld1q_f64(v.as_ptr().add(2));
                vst1q_f64(acc.as_mut_ptr().add(2), vaddq_f64(a1, vmulq_f64(s, v1)));
            } else {
                acc[2] += scale * *v.get_unchecked(2);
            }
        }
        return;
    }
    #[cfg(target_arch = "x86_64")]
    {
        // SAFETY: SSE2 is mandatory on all x86_64 targets; C is 3 or 4 and v.len() >= C.
        unsafe {
            use std::arch::x86_64::*;
            let s = _mm_set1_pd(scale);
            let a0 = _mm_loadu_pd(acc.as_ptr());
            let v0 = _mm_loadu_pd(v.as_ptr());
            _mm_storeu_pd(acc.as_mut_ptr(), _mm_add_pd(a0, _mm_mul_pd(s, v0)));
            if C == 4 {
                let a1 = _mm_loadu_pd(acc.as_ptr().add(2));
                let v1 = _mm_loadu_pd(v.as_ptr().add(2));
                _mm_storeu_pd(acc.as_mut_ptr().add(2), _mm_add_pd(a1, _mm_mul_pd(s, v1)));
            } else {
                acc[2] += scale * *v.get_unchecked(2);
            }
        }
        return;
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    for c in 0..C {
        acc[c] += scale * v[c];
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn sum_segment_avx2<const N: usize, const ORDER: usize>(p: usize, b: &[[f64; N]; 3], segment: &[[f64; 4]]) -> [[f64; 4]; 3] {
    use std::arch::x86_64::*;
    let mut h0 = _mm256_setzero_pd();
    let mut h1 = _mm256_setzero_pd();
    let mut h2 = _mm256_setzero_pd();
    for i in 0..N {
        if i > p {
            break;
        }
        let q = _mm256_loadu_pd(segment.get_unchecked(i).as_ptr());
        h0 = _mm256_add_pd(h0, _mm256_mul_pd(_mm256_set1_pd(b[0][i]), q));
        if ORDER >= 1 {
            h1 = _mm256_add_pd(h1, _mm256_mul_pd(_mm256_set1_pd(b[1][i]), q));
        }
        if ORDER >= 2 {
            h2 = _mm256_add_pd(h2, _mm256_mul_pd(_mm256_set1_pd(b[2][i]), q));
        }
    }
    let mut out = [[0.0f64; 4]; 3];
    _mm256_storeu_pd(out[0].as_mut_ptr(), h0);
    if ORDER >= 1 {
        _mm256_storeu_pd(out[1].as_mut_ptr(), h1);
    }
    if ORDER >= 2 {
        _mm256_storeu_pd(out[2].as_mut_ptr(), h2);
    }
    out
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn sum_patch_avx2<const NU: usize, const NV: usize, const ORDER: usize>(
    pu: usize,
    pv: usize,
    bu: &[[f64; NU]; 3],
    bv: &[[f64; NV]; 3],
    patch: &[[f64; 4]],
) -> [[[f64; 4]; 3]; 3] {
    use std::arch::x86_64::*;
    let mut h = [[_mm256_setzero_pd(); 3]; 3];
    for i in 0..NU {
        if i > pu {
            break;
        }
        let row = &patch[i * (pv + 1)..][..pv + 1];
        let mut r = [_mm256_setzero_pd(); 3];
        for j in 0..NV {
            if j > pv {
                break;
            }
            let q = _mm256_loadu_pd(row.get_unchecked(j).as_ptr());
            for l in 0..ORDER + 1 {
                r[l] = _mm256_add_pd(r[l], _mm256_mul_pd(_mm256_set1_pd(bv[l][j]), q));
            }
        }
        for k in 0..ORDER + 1 {
            let f = _mm256_set1_pd(bu[k][i]);
            for l in 0..ORDER + 1 {
                if k + l <= ORDER {
                    h[k][l] = _mm256_add_pd(h[k][l], _mm256_mul_pd(f, r[l]));
                }
            }
        }
    }
    let mut out = [[[0.0f64; 4]; 3]; 3];
    for k in 0..ORDER + 1 {
        for l in 0..ORDER + 1 {
            if k + l <= ORDER {
                _mm256_storeu_pd(out[k][l].as_mut_ptr(), h[k][l]);
            }
        }
    }
    out
}

/// What is made from a curve or surface on first use; clones share it (until changed).
/// (Made from the start, so that every evaluation of a curve or surface takes the same
/// way and agrees with the others to the last bit.)
pub(super) struct Shared<T>(Arc<OnceLock<Option<T>>>);

/// A B-spline strip's rulings (straight one way: one span of degree 1), at parameters taken
/// closely the other way.
pub(crate) struct Rulings {
    /// Straight along u (else along v).
    pub(crate) along_u: bool,
    /// The parameter range along the rulings.
    pub(crate) range: (f64, f64),
    /// Each ruling's parameter the other way and its ends.
    pub(crate) lines: Vec<(f64, Point, Point)>,
    /// The longest ruling's length.
    pub(crate) length: f64,
    /// How far a point of the strip may lie from the nearest of the rulings kept, at most (as
    /// measured between them, twice over; 0 until set): a point farther from all of them
    /// than the classifying distance and this lies off the strip by more than that distance.
    pub(crate) gap: f64,
    /// The boxes of the rulings in blocks of [`RULING_BLOCK`], in order (each holding its
    /// rulings' ends, so the segments between them).
    boxes: Vec<(Point, Point)>,
    /// The block the last search found the nearest ruling in, searched first.
    last: AtomicUsize,
}

/// The rulings in a block of [`Rulings::boxes`].
const RULING_BLOCK: usize = 16;

impl Rulings {
    pub(crate) fn new(along_u: bool, range: (f64, f64), lines: Vec<(f64, Point, Point)>) -> Rulings {
        let length = lines.iter().map(|l| l.1.distance(l.2)).fold(0.0, f64::max);
        let boxes = lines
            .chunks(RULING_BLOCK)
            .map(|block| {
                let mut lo = Point::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
                let mut hi = Point::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
                for &(_, s, e) in block {
                    for q in [s, e] {
                        lo = Point::new(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
                        hi = Point::new(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
                    }
                }
                (lo, hi)
            })
            .collect();
        Rulings { along_u, range, lines, length, gap: 0.0, boxes, last: AtomicUsize::new(0) }
    }

    /// The point of the rulings nearest `p`: its distance and its parameters `(u, v)` (the
    /// first of equally near ones). (The block found last searched first, then the others
    /// whose boxes come as near: no ruling in a block lies nearer than its box.)
    pub(crate) fn nearest(&self, p: Point) -> (f64, (f64, f64)) {
        let (a, b) = self.range;
        let blocks = self.boxes.len();
        // (Distance, ruling index, parameter along.)
        let scan = |block: usize, best: &mut (f64, usize, f64)| {
            let from = block * RULING_BLOCK;
            for (i, &(_, s, e)) in self.lines[from..(from + RULING_BLOCK).min(self.lines.len())].iter().enumerate() {
                let d = e - s;
                let length2 = d.dot(d);
                let t = if length2 > 0.0 { ((p - s).dot(d) / length2).clamp(0.0, 1.0) } else { 0.0 };
                let distance = (s + d * t).distance(p);
                if distance < best.0 || (distance == best.0 && from + i < best.1) {
                    *best = (distance, from + i, t);
                }
            }
        };
        let mut best = (f64::INFINITY, usize::MAX, 0.0);
        if blocks == 0 {
            return (f64::INFINITY, (a, a));
        }
        let first = self.last.load(Ordering::Relaxed).min(blocks - 1);
        scan(first, &mut best);
        for block in (0..blocks).filter(|&k| k != first) {
            let (lo, hi) = self.boxes[block];
            let gap = |x: f64, l: f64, h: f64| if x < l { l - x } else if x > h { x - h } else { 0.0 };
            let (gx, gy, gz) = (gap(p.x, lo.x, hi.x), gap(p.y, lo.y, hi.y), gap(p.z, lo.z, hi.z));
            if (gx * gx + gy * gy + gz * gz).sqrt() * (1.0 - 1e-12) > best.0 {
                continue;
            }
            scan(block, &mut best);
        }
        if best.1 == usize::MAX {
            return (f64::INFINITY, (a, a));
        }
        self.last.store(best.1 / RULING_BLOCK, Ordering::Relaxed);
        let (w, along) = (self.lines[best.1].0, a + (b - a) * best.2);
        (best.0, if self.along_u { (along, w) } else { (w, along) })
    }
}

/// The Bézier patches of a surface, with what else is found from it once: clones share
/// them (until changed).
#[derive(Clone, Default)]
pub(super) struct PatchCache(Arc<SurfaceShared>);

/// What a surface's clones share: its patches, and how it turns along its middle iso-lines
/// (see `geometry::extrema`).
#[derive(Default)]
pub(crate) struct SurfaceShared {
    patches: OnceLock<Option<Patches>>,
    pub(crate) turning: OnceLock<((f64, bool), (f64, bool))>,
    pub(crate) close_samples: OnceLock<(usize, usize)>,
    /// The rulings of a strip ruled one way (see `boolean::geom`); `None` for others.
    pub(crate) rulings: OnceLock<Option<Rulings>>,
    /// The segment and screw a strip was swept from, where it was (see [`super::screw_strip`]).
    pub(crate) screw: OnceLock<super::screw_strip::ScrewStrip>,
    /// Its parameter steps for a 3D distance, with that distance (by bits): the first asked
    /// for (see `geometry::resolution`).
    pub(crate) resolution: OnceLock<(u64, (f64, f64))>,
}

impl PartialEq for PatchCache {
    /// (What the surface is, not the cache, makes them equal.)
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl std::fmt::Debug for PatchCache {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Shared")
    }
}
/// The Bézier segments of a curve, with what else is kept with it: clones share them
/// (until changed).
#[derive(Clone, Default)]
pub(super) struct SegmentCache(Arc<CurveShared>);

/// What a curve's clones share: its segments, and the screw it is a helix of where it is one
/// (see [`super::screw_strip`]).
#[derive(Default)]
pub(crate) struct CurveShared {
    segments: OnceLock<Option<Segments>>,
    pub(crate) helix: OnceLock<super::screw_strip::Helix>,
}

impl PartialEq for SegmentCache {
    /// (What the curve is, not the cache, makes them equal.)
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl std::fmt::Debug for SegmentCache {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Shared")
    }
}

impl SegmentCache {
    /// The segments `make` makes the first time (`None`: too many to keep).
    pub(super) fn get(&self, make: impl FnOnce() -> Option<Segments>) -> Option<&Segments> {
        self.0.segments.get_or_init(make).as_ref()
    }

    pub(super) fn shared(&self) -> &CurveShared {
        &self.0
    }
}

impl<T> Clone for Shared<T> {
    fn clone(&self) -> Self {
        Shared(self.0.clone())
    }
}

impl<T> Default for Shared<T> {
    fn default() -> Self {
        Shared(Arc::new(OnceLock::new()))
    }
}

impl<T> PartialEq for Shared<T> {
    /// (What the curve or surface is, not the cache, makes them equal.)
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl<T> std::fmt::Debug for Shared<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Shared")
    }
}

impl<T> Shared<T> {
    /// What `make` makes the first time (`None`: too much to keep).
    pub(super) fn get(&self, make: impl FnOnce() -> Option<T>) -> Option<&T> {
        self.0.get_or_init(make).as_ref()
    }
}

/// Which surfaces share a patch cache (clones of one surface, unchanged): a key for other
/// caches of what is computed from a surface, holding on to it so that it stays unique.
#[derive(Clone)]
pub(crate) struct SurfaceId(Arc<SurfaceShared>);

impl PartialEq for SurfaceId {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }
}

impl Eq for SurfaceId {}

impl std::hash::Hash for SurfaceId {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        Arc::as_ptr(&self.0).hash(state)
    }
}

impl PatchCache {
    pub(super) fn id(&self) -> SurfaceId {
        SurfaceId(self.0.clone())
    }

    /// The patches `make` makes the first time (`None`: too many to keep).
    pub(super) fn get(&self, make: impl FnOnce() -> Option<Patches>) -> Option<&Patches> {
        self.0.patches.get_or_init(make).as_ref()
    }

    pub(super) fn shared(&self) -> &SurfaceShared {
        &self.0
    }
}

/// Bézier patches: their breaks along u and v and the control points `(w P, w)` of each,
/// patch by patch.
pub(super) struct Patches {
    u_breaks: Vec<f64>,
    v_breaks: Vec<f64>,
    u_degree: usize,
    v_degree: usize,
    /// Patch `(a, b)` holds `(u_degree + 1) × (v_degree + 1)` points from
    /// `(a · v_patches + b) · (u_degree + 1) · (v_degree + 1)`, row by row along u: each
    /// `(w P, w)`, four numbers, on a rational surface, else `P`, three (a long sweep's
    /// surfaces hold millions of them).
    points: Vec<f64>,
    /// Weights other than 1 (else the sums skip them and the quotient rule).
    rational: bool,
    /// Each patch's box of its control points (`[x0, y0, z0, x1, y1, z1]`, in patch order),
    /// where all weights are positive: the patch lies in their convex hull, so in the box.
    boxes: Option<Vec<[f64; 6]>>,
    /// The patches along u and v found last, tried first.
    hints: Hint<2>,
}

/// The pieces found last by a lookup among breaks (see [`locate`]): where the next
/// evaluation most often is, Newton steps and marching moving little between them. On a
/// cache line of its own, so that its updates do not take from other threads the line of
/// the breaks they read.
#[repr(align(64))]
pub(super) struct Hint<const N: usize>([AtomicUsize; N]);

impl<const N: usize> Default for Hint<N> {
    fn default() -> Self {
        Hint(std::array::from_fn(|_| AtomicUsize::new(0)))
    }
}

/// More control points than this are not kept (the surface is evaluated as before): up to
/// 64 MB of them, as a rolling-ball tool's surfaces of a few hundred sections need.
const MOST_POINTS: usize = 1 << 21;

impl Patches {
    /// The patches of the surface with these knots and control points `(w P, w)`
    /// (`net[i][j]`, `i` along u); `None` if they would be too many.
    pub(super) fn new(u: &KnotVector, v: &KnotVector, net: &[Vec<[f64; 4]>]) -> Option<Patches> {
        let (nu, nv) = (net.len(), net[0].len());
        let (u_flat, v_flat) = (flat_knots(u), flat_knots(v));
        let (u_breaks, v_breaks) = (breaks(&u_flat, u.degree, nu), breaks(&v_flat, v.degree, nv));
        let (pu, pv) = (u.degree, v.degree);
        let (npu, npv) = (u_breaks.len() - 1, v_breaks.len() - 1);
        if npu * (pu + 1) * npv * (pv + 1) > MOST_POINTS {
            return None;
        }
        // Along u, each control point a row of the net.
        let rows: Vec<f64> = net.iter().flat_map(|row| row.iter().flatten().copied()).collect();
        let rows = split(&u_flat, u.degree, nu, &rows, 4 * nv);
        // Then along v, all rows at once (each control point along v a column of the rows:
        // the same sums, number by number, as row by row).
        let r = rows.len() / (4 * nv);
        let mut columns: Vec<f64> = Vec::with_capacity(rows.len());
        for j in 0..nv {
            for row in rows.chunks(4 * nv) {
                columns.extend_from_slice(&row[4 * j..4 * j + 4]);
            }
        }
        let grid = split(&v_flat, v.degree, nv, &columns, 4 * r);
        // Patch by patch: row a (pu + 1) + i, column b (pv + 1) + j at (column r + row) 4.
        let at = |a: usize, b: usize, i: usize, j: usize| ((b * (pv + 1) + j) * r + a * (pu + 1) + i) * 4;
        let each = |f: &mut dyn FnMut(usize)| {
            for a in 0..npu {
                for b in 0..npv {
                    for i in 0..=pu {
                        for j in 0..=pv {
                            f(at(a, b, i, j));
                        }
                    }
                }
            }
        };
        let mut rational = false;
        each(&mut |k| rational |= grid[k + 3] != 1.0);
        let lanes = if rational { 4 } else { 3 };
        let mut points = Vec::with_capacity(npu * npv * (pu + 1) * (pv + 1) * lanes);
        each(&mut |k| points.extend_from_slice(&grid[k..k + lanes]));
        let n = (pu + 1) * (pv + 1);
        let boxes = points
            .chunks(n * lanes)
            .map(|patch| {
                let mut b = [f64::INFINITY, f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
                for q in patch.chunks(lanes) {
                    let w = if rational { q[3] } else { 1.0 };
                    if !(w > 0.0) {
                        return None;
                    }
                    for c in 0..3 {
                        let x = q[c] / w;
                        b[c] = b[c].min(x);
                        b[3 + c] = b[3 + c].max(x);
                    }
                }
                Some(b)
            })
            .collect();
        Some(Patches { u_breaks, v_breaks, u_degree: pu, v_degree: pv, points, rational, boxes, hints: Hint::default() })
    }

    /// A lower bound on the distance from `p` to the surface: its distance to the nearest of
    /// the patches' boxes; `None` where a weight is not positive.
    pub(super) fn distance_at_least(&self, p: Point) -> Option<f64> {
        let boxes = self.boxes.as_ref()?;
        let q = [p.x, p.y, p.z];
        let squared = boxes
            .iter()
            .map(|b| (0..3).map(|c| (b[c] - q[c]).max(q[c] - b[3 + c]).max(0.0).powi(2)).sum::<f64>())
            .fold(f64::INFINITY, f64::min);
        Some(squared.sqrt())
    }

    /// How many patches there are.
    pub(super) fn count(&self) -> usize {
        (self.u_breaks.len() - 1) * (self.v_breaks.len() - 1)
    }

    /// Patch `k`'s points, of `C` numbers each (`C` 4 on a rational surface, else 3).
    #[inline(always)]
    fn patch<const C: usize>(&self, k: usize) -> &[[f64; C]] {
        debug_assert_eq!(C, if self.rational { 4 } else { 3 });
        let n = (self.u_degree + 1) * (self.v_degree + 1);
        self.points[k * n * C..][..n * C].as_chunks::<C>().0
    }

    /// The parameter bounds `(u0, u1, v0, v1)`.
    pub(super) fn bounds(&self) -> (f64, f64, f64, f64) {
        let (u, v) = (&self.u_breaks, &self.v_breaks);
        (u[0], u[u.len() - 1], v[0], v[v.len() - 1])
    }

    /// The point and its derivatives up to `order` (at most 2) at `(u, v)`; `None` above
    /// degree 25, and beyond the bounds by more than an end patch's length (where a short end
    /// patch's polynomial, far from its own range, magnifies rounding: the B-spline's knot
    /// window is evaluated instead).
    pub(super) fn evaluate(&self, u: f64, v: f64, order: usize) -> Option<Derivatives> {
        if !(near(&self.u_breaks, u) && near(&self.v_breaks, v)) {
            return None;
        }
        match order {
            0 => self.evaluate_to::<0>(u, v),
            1 => self.evaluate_to::<1>(u, v),
            _ => self.evaluate_to::<2>(u, v),
        }
    }

    /// The point and its derivatives `S(k, l)` of orders `k + l <= 3` at `(u, v)` as
    /// coordinates (`[k][l]`, the others zero); `None` as for [`Self::evaluate`].
    pub(super) fn evaluate3(&self, u: f64, v: f64) -> Option<[[[f64; 3]; 4]; 4]> {
        let (u0, u1, v0, v1) = self.bounds();
        if !(u0..=u1).contains(&u) || !(v0..=v1).contains(&v) {
            return None;
        }
        match (self.u_degree.max(self.v_degree), self.rational) {
            (0..=3, false) => Some(self.sums3::<4, 3>(u, v)),
            (0..=3, true) => Some(self.sums3::<4, 4>(u, v)),
            (4..=8, false) => Some(self.sums3::<9, 3>(u, v)),
            (4..=8, true) => Some(self.sums3::<9, 4>(u, v)),
            (9..=25, false) => Some(self.sums3::<26, 3>(u, v)),
            (9..=25, true) => Some(self.sums3::<26, 4>(u, v)),
            _ => None,
        }
    }

    /// [`Self::evaluate3`] with arrays of `N` (more than the degrees).
    fn sums3<const N: usize, const C: usize>(&self, u: f64, v: f64) -> [[[f64; 3]; 4]; 4] {
        const ORDER: usize = 3;
        let (pu, pv) = (self.u_degree, self.v_degree);
        let (a, s, ku) = locate(&self.u_breaks, u, &self.hints.0[0]);
        let (b, t, kv) = locate(&self.v_breaks, v, &self.hints.0[1]);
        let bu = bernstein3::<N>(pu, s, ku);
        let bv = bernstein3::<N>(pv, t, kv);
        let npv = self.v_breaks.len() - 1;
        let patch = self.patch::<C>(a * npv + b);
        // Homogeneous sums h[k][l] = Σ B_i^(k) B_j^(l) (w P, w) for k + l <= 3, along v first.
        let mut h = [[[0.0f64; 4]; 4]; 4];
        for i in 0..=pu {
            let row = &patch[i * (pv + 1)..][..pv + 1];
            let mut r = [[0.0f64; 4]; 4];
            for j in 0..=pv {
                let q = row[j];
                for l in 0..=ORDER {
                    mul_add_c::<C>(&mut r[l], bv[l][j], &q);
                }
            }
            for k in 0..=ORDER {
                let f = bu[k][i];
                for l in 0..=ORDER - k {
                    mul_add_c::<C>(&mut h[k][l], f, &r[l]);
                }
            }
        }
        let mut out = [[[0.0f64; 3]; 4]; 4];
        if !self.rational {
            for k in 0..=ORDER {
                for l in 0..=ORDER - k {
                    out[k][l] = [h[k][l][0], h[k][l][1], h[k][l][2]];
                }
            }
            return out;
        }
        // The quotient rule.
        let table: Vec<Vec<[f64; 4]>> = h.iter().map(|row| row.iter().map(|q| [q[0], q[1], q[2], q[C - 1]]).collect()).collect();
        let s = crate::pieces::set18::rational_derivatives(&table, ORDER);
        for k in 0..=ORDER {
            for l in 0..=ORDER - k {
                out[k][l] = s[k][l];
            }
        }
        out
    }

    /// [`Self::evaluate`] at `(u, v)` for each `u` of `us` (best ascending), into `out`, bit
    /// for bit the same: each patch row is summed along v once for all the `u`s in the
    /// patch, then each `u` sums the rows. `false` (and `out` untouched) where `v` is out of
    /// bounds or the degree above 25; a `u` out of bounds gets `None`.
    pub(super) fn evaluate_along_u(&self, us: &[f64], v: f64, order: usize, out: &mut Vec<Option<Derivatives>>) -> bool {
        let (_, _, v0, v1) = self.bounds();
        if !(v0..=v1).contains(&v) || self.u_degree.max(self.v_degree) > 25 {
            return false;
        }
        macro_rules! sized {
            ($nu:expr, $nv:expr, $exact:literal) => {
                match (order, self.rational) {
                    (0, false) => self.along_u::<{ $nu }, { $nv }, 0, $exact, 3>(us, v, out),
                    (0, true) => self.along_u::<{ $nu }, { $nv }, 0, $exact, 4>(us, v, out),
                    (1, false) => self.along_u::<{ $nu }, { $nv }, 1, $exact, 3>(us, v, out),
                    (1, true) => self.along_u::<{ $nu }, { $nv }, 1, $exact, 4>(us, v, out),
                    (_, false) => self.along_u::<{ $nu }, { $nv }, 2, $exact, 3>(us, v, out),
                    (_, true) => self.along_u::<{ $nu }, { $nv }, 2, $exact, 4>(us, v, out),
                }
            };
        }
        // (The usual low degrees with sizes known to the compiler, as for single points.)
        macro_rules! exact {
            ($(($pu:literal, $pv:literal)),*) => {
                match (self.u_degree, self.v_degree) {
                    $(($pu, $pv) => {
                        sized!($pu + 1, $pv + 1, true);
                        return true;
                    })*
                    _ => {}
                }
            };
        }
        exact!((1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (3, 3), (1, 4), (1, 7), (1, 5), (2, 5), (3, 5), (5, 1), (5, 2), (5, 3));
        match self.u_degree.max(self.v_degree) {
            0..=3 => sized!(4, 4, false),
            4..=5 => sized!(6, 6, false),
            6..=8 => sized!(9, 9, false),
            _ => sized!(26, 26, false),
        }
        true
    }

    /// With arrays of `NU` and `NV` (the degrees plus one if `EXACT`, else more than them).
    fn along_u<const NU: usize, const NV: usize, const ORDER: usize, const EXACT: bool, const C: usize>(&self, us: &[f64], v: f64, out: &mut Vec<Option<Derivatives>>) {
        let (pu, pv) = if EXACT { (NU - 1, NV - 1) } else { (self.u_degree, self.v_degree) };
        let (u0, u1, _, _) = self.bounds();
        let (b, t, kv) = locate(&self.v_breaks, v, &self.hints.0[1]);
        let bv = bernstein::<NV, ORDER>(pv, t, kv);
        let npv = self.v_breaks.len() - 1;
        // The rows of the patch in use summed along v, per derivative order in v (as `sums`
        // forms them, over the same ranges).
        let mut rows = [[[0.0f64; 4]; 3]; NU];
        let mut summed = usize::MAX;
        out.reserve(us.len());
        for &u in us {
            if !(u0..=u1).contains(&u) {
                out.push(None);
                continue;
            }
            let (a, s, ku) = locate(&self.u_breaks, u, &self.hints.0[0]);
            if a != summed {
                summed = a;
                let patch = self.patch::<C>(a * npv + b);
                for i in 0..NU {
                    if i > pu {
                        break;
                    }
                    let row = &patch[i * (pv + 1)..][..pv + 1];
                    let mut r = [[0.0f64; 4]; 3];
                    for j in 0..NV {
                        if j > pv {
                            break;
                        }
                        let q = row[j];
                        for l in 0..ORDER + 1 {
                            mul_add_c::<C>(&mut r[l], bv[l][j], &q);
                        }
                    }
                    rows[i] = r;
                }
            }
            let bu = bernstein::<NU, ORDER>(pu, s, ku);
            let mut h = [[[0.0f64; 4]; 3]; 3];
            for i in 0..NU {
                if i > pu {
                    break;
                }
                let r = &rows[i];
                for k in 0..ORDER + 1 {
                    let f = bu[k][i];
                    for l in 0..ORDER + 1 {
                        if k + l <= ORDER {
                            mul_add_c::<C>(&mut h[k][l], f, &r[l]);
                        }
                    }
                }
            }
            out.push(Some(if C == 3 {
                let vector = |c: [f64; 4]| Vector::new(c[0], c[1], c[2]);
                Derivatives {
                    point: Point::new(h[0][0][0], h[0][0][1], h[0][0][2]),
                    du: vector(h[1][0]),
                    dv: vector(h[0][1]),
                    duu: vector(h[2][0]),
                    dvv: vector(h[0][2]),
                    duv: vector(h[1][1]),
                }
            } else {
                project(&h, ORDER)
            }));
        }
    }

    fn evaluate_to<const ORDER: usize>(&self, u: f64, v: f64) -> Option<Derivatives> {
        if self.rational { self.evaluate_with::<ORDER, 4>(u, v) } else { self.evaluate_with::<ORDER, 3>(u, v) }
    }

    /// With `C` components of the control points: 4 (`w P` and `w`), or 3 when the weights
    /// are all 1.
    fn evaluate_with<const ORDER: usize, const C: usize>(&self, u: f64, v: f64) -> Option<Derivatives> {
        // The usual low degrees with sizes known to the compiler, others in larger arrays.
        macro_rules! exact {
            ($(($pu:literal, $pv:literal)),*) => {
                match (self.u_degree, self.v_degree) {
                    $(($pu, $pv) => return Some(self.sums::<{ $pu + 1 }, { $pv + 1 }, ORDER, true, C>(u, v)),)*
                    _ => {}
                }
            };
        }
        // (Degree 5 one way: a sweep under a screw, its surfaces fitted along the turn.)
        exact!((1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (3, 3), (1, 4), (1, 7), (1, 8), (3, 4), (4, 3), (4, 4), (3, 8), (6, 6), (8, 6), (6, 8), (1, 5), (2, 5), (3, 5), (5, 1), (5, 2), (5, 3), (5, 5));
        match self.u_degree.max(self.v_degree) {
            0..=5 => Some(self.sums::<6, 6, ORDER, false, C>(u, v)),
            6..=8 => Some(self.sums::<9, 9, ORDER, false, C>(u, v)),
            9..=25 => Some(self.sums::<26, 26, ORDER, false, C>(u, v)),
            _ => None,
        }
    }

    /// The evaluation with arrays of `NU` and `NV` (the degrees plus one if `EXACT`, else
    /// more than them).
    #[inline(always)]
    fn sums<const NU: usize, const NV: usize, const ORDER: usize, const EXACT: bool, const C: usize>(&self, u: f64, v: f64) -> Derivatives {
        let (pu, pv) = if EXACT { (NU - 1, NV - 1) } else { (self.u_degree, self.v_degree) };
        let (a, s, ku) = locate(&self.u_breaks, u, &self.hints.0[0]);
        let (b, t, kv) = locate(&self.v_breaks, v, &self.hints.0[1]);
        let bu = bernstein::<NU, ORDER>(pu, s, ku);
        let bv = bernstein::<NV, ORDER>(pv, t, kv);
        let npv = self.v_breaks.len() - 1;
        let patch = self.patch::<C>(a * npv + b);
        // Homogeneous sums h[k][l] = Σ B_i^(k) B_j^(l) (w P, w) for k + l <= ORDER.
        // (Every loop over a range known to the compiler, cut short at the degree: with the
        // exact sizes they unroll, the sums kept in registers, in the same order.)
        let mut h = [[[0.0f64; 4]; 3]; 3];
        #[cfg(target_arch = "x86_64")]
        let done_avx2 = if C == 4 && std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: runtime-checked for AVX2 above; when C == 4, &[ [f64; C] ] has identical layout to &[[f64; 4]].
            let patch4 = unsafe { std::slice::from_raw_parts(patch.as_ptr().cast::<[f64; 4]>(), patch.len()) };
            h = unsafe { sum_patch_avx2::<NU, NV, ORDER>(pu, pv, &bu, &bv, patch4) };
            true
        } else {
            false
        };
        #[cfg(not(target_arch = "x86_64"))]
        let done_avx2 = false;
        if !done_avx2 {
            for i in 0..NU {
                if i > pu {
                    break;
                }
                let row = &patch[i * (pv + 1)..][..pv + 1];
                // Along v first: row sums for each derivative order in v.
                let mut r = [[0.0f64; 4]; 3];
                for j in 0..NV {
                    if j > pv {
                        break;
                    }
                    let q = row[j];
                    for l in 0..ORDER + 1 {
                        mul_add_c::<C>(&mut r[l], bv[l][j], &q);
                    }
                }
                for k in 0..ORDER + 1 {
                    let f = bu[k][i];
                    for l in 0..ORDER + 1 {
                        if k + l <= ORDER {
                            mul_add_c::<C>(&mut h[k][l], f, &r[l]);
                        }
                    }
                }
            }
        }
        if C == 3 {
            // Weights of 1: the sums are the point and derivatives.
            let vector = |c: [f64; 4]| Vector::new(c[0], c[1], c[2]);
            return Derivatives {
                point: Point::new(h[0][0][0], h[0][0][1], h[0][0][2]),
                du: vector(h[1][0]),
                dv: vector(h[0][1]),
                duu: vector(h[2][0]),
                dvv: vector(h[0][2]),
                duv: vector(h[1][1]),
            };
        }
        project(&h, ORDER)
    }
}

/// Bézier segments of a curve: their breaks and the control points `(w P, w)` of each
/// (`degree + 1` per segment); 2D points have `z = 0`.
pub(super) struct Segments {
    breaks: Vec<f64>,
    degree: usize,
    points: Vec<[f64; 4]>,
    /// Weights other than 1.
    rational: bool,
    /// For a periodic curve, its period's range (parameters outside are wrapped into it).
    period: Option<(f64, f64)>,
    /// The segment found last, tried first.
    hint: Hint<1>,
}

impl Segments {
    /// The segments of the curve with these flat knots and control points `(w P, w)` (as many
    /// as the flat knots need, a periodic curve's repeated); `None` if too many.
    pub(super) fn new(flat: &[f64], degree: usize, points: &[[f64; 4]], periodic: bool) -> Option<Segments> {
        let count = points.len();
        let breaks = breaks(flat, degree, count);
        if (breaks.len() - 1) * (degree + 1) > MOST_POINTS {
            return None;
        }
        let flat_points: Vec<f64> = points.iter().flatten().copied().collect();
        let split = split(flat, degree, count, &flat_points, 4);
        let points: Vec<[f64; 4]> = split.chunks(4).map(|c| [c[0], c[1], c[2], c[3]]).collect();
        let rational = points.iter().any(|q| q[3] != 1.0);
        let period = periodic.then(|| (breaks[0], breaks[breaks.len() - 1]));
        Some(Segments { breaks, degree, points, rational, period, hint: Hint::default() })
    }

    /// The point and its derivatives up to `order` (at most 2) at `t` as coordinates;
    /// `None` above degree 25, and outside the range of a curve that is not periodic (as for
    /// patches).
    pub(super) fn evaluate(&self, t: f64, order: usize) -> Option<[[f64; 3]; 3]> {
        let (lo, hi) = (self.breaks[0], self.breaks[self.breaks.len() - 1]);
        let t = match self.period {
            Some(_) if !(lo..=hi).contains(&t) => lo + (t - lo).rem_euclid(hi - lo),
            None if !(lo..=hi).contains(&t) => return None,
            _ => t,
        };
        match order {
            0 => self.evaluate_to::<0>(t),
            1 => self.evaluate_to::<1>(t),
            _ => self.evaluate_to::<2>(t),
        }
    }

    fn evaluate_to<const ORDER: usize>(&self, t: f64) -> Option<[[f64; 3]; 3]> {
        if self.rational { self.evaluate_with::<ORDER, 4>(t) } else { self.evaluate_with::<ORDER, 3>(t) }
    }

    fn evaluate_with<const ORDER: usize, const C: usize>(&self, t: f64) -> Option<[[f64; 3]; 3]> {
        Some(match self.degree {
            1 => self.sums::<2, ORDER, true, C>(t),
            2 => self.sums::<3, ORDER, true, C>(t),
            3 => self.sums::<4, ORDER, true, C>(t),
            4 => self.sums::<5, ORDER, true, C>(t),
            5 => self.sums::<6, ORDER, true, C>(t),
            0..=8 => self.sums::<9, ORDER, false, C>(t),
            9..=25 => self.sums::<26, ORDER, false, C>(t),
            _ => return None,
        })
    }

    #[inline(always)]
    fn sums<const N: usize, const ORDER: usize, const EXACT: bool, const C: usize>(&self, t: f64) -> [[f64; 3]; 3] {
        let p = if EXACT { N - 1 } else { self.degree };
        let (k, s, scale) = locate(&self.breaks, t, &self.hint.0[0]);
        let b = bernstein::<N, ORDER>(p, s, scale);
        let segment = &self.points[k * (p + 1)..][..p + 1];
        // (Loops over ranges known to the compiler, as in the patches' sums.)
        let mut h = [[0.0f64; 4]; 3];
        #[cfg(target_arch = "x86_64")]
        if C == 4 && std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: runtime-checked for AVX2 above; C == 4.
            h = unsafe { sum_segment_avx2::<N, ORDER>(p, &b, segment) };
        } else {
            for i in 0..N {
                if i > p {
                    break;
                }
                let q = segment[i];
                for l in 0..ORDER + 1 {
                    if C == 4 {
                        mul_add_c::<4>(&mut h[l], b[l][i], &q);
                    } else {
                        let f = b[l][i];
                        for c in 0..C {
                            h[l][c] += f * q[c];
                        }
                    }
                }
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        for i in 0..N {
            if i > p {
                break;
            }
            let q = segment[i];
            for l in 0..ORDER + 1 {
                if C == 4 {
                    mul_add_c::<4>(&mut h[l], b[l][i], &q);
                } else {
                    let f = b[l][i];
                    for c in 0..C {
                        h[l][c] += f * q[c];
                    }
                }
            }
        }
        if C == 3 {
            // Weights of 1: the sums are the point and derivatives.
            return [[h[0][0], h[0][1], h[0][2]], [h[1][0], h[1][1], h[1][2]], [h[2][0], h[2][1], h[2][2]]];
        }
        // From homogeneous sums to the point and derivatives (the quotient rule).
        let inv_w = 1.0 / h[0][3];
        let mut out = [[0.0f64; 3]; 3];
        for c in 0..3 {
            out[0][c] = h[0][c] * inv_w;
        }
        if ORDER >= 1 {
            for c in 0..3 {
                out[1][c] = (h[1][c] - h[1][3] * out[0][c]) * inv_w;
            }
        }
        if ORDER >= 2 {
            for c in 0..3 {
                out[2][c] = (h[2][c] - 2.0 * h[1][3] * out[1][c] - h[2][3] * out[0][c]) * inv_w;
            }
        }
        out
    }
}

/// A point of a surface and its derivatives (those not asked for are zero).
pub(super) struct Derivatives {
    pub point: Point,
    pub du: Vector,
    pub dv: Vector,
    pub duu: Vector,
    pub dvv: Vector,
    pub duv: Vector,
}

/// From homogeneous sums to the point and derivatives (the quotient rule).
fn project(a: &[[[f64; 4]; 3]; 3], order: usize) -> Derivatives {
    let inv_w = 1.0 / a[0][0][3];
    let s = [a[0][0][0] * inv_w, a[0][0][1] * inv_w, a[0][0][2] * inv_w];
    let vector = |c: [f64; 3]| Vector::new(c[0], c[1], c[2]);
    let zero = Vector::new(0.0, 0.0, 0.0);
    let point = Point::new(s[0], s[1], s[2]);
    if order == 0 {
        return Derivatives { point, du: zero, dv: zero, duu: zero, dvv: zero, duv: zero };
    }
    let first = |k: usize, l: usize| std::array::from_fn::<f64, 3, _>(|c| (a[k][l][c] - a[k][l][3] * s[c]) * inv_w);
    let (s_u, s_v) = (first(1, 0), first(0, 1));
    if order == 1 {
        return Derivatives { point, du: vector(s_u), dv: vector(s_v), duu: zero, dvv: zero, duv: zero };
    }
    let s_uu: [f64; 3] = std::array::from_fn(|c| (a[2][0][c] - 2.0 * a[1][0][3] * s_u[c] - a[2][0][3] * s[c]) * inv_w);
    let s_vv: [f64; 3] = std::array::from_fn(|c| (a[0][2][c] - 2.0 * a[0][1][3] * s_v[c] - a[0][2][3] * s[c]) * inv_w);
    let s_uv: [f64; 3] = std::array::from_fn(|c| (a[1][1][c] - a[1][0][3] * s_v[c] - a[0][1][3] * s_u[c] - a[1][1][3] * s[c]) * inv_w);
    Derivatives { point, du: vector(s_u), dv: vector(s_v), duu: vector(s_uu), dvv: vector(s_vv), duv: vector(s_uv) }
}

/// Whether `t` is within the breaks, or beyond them by at most the end patch's length (where
/// its polynomial, the B-spline's own there, is still near its range). Not a NaN.
#[inline(always)]
fn near(breaks: &[f64], t: f64) -> bool {
    let (lo, hi) = (breaks[0], breaks[breaks.len() - 1]);
    t >= lo - (breaks[1] - lo) && t <= hi + (hi - breaks[breaks.len() - 2])
}

/// The patch of `t` among the breaks (the last whose start is at most `t`, an end one
/// outside), `t`'s place in it (0 to 1 inside) and the derivative of that place in `t`.
/// The patch `hint` holds is tried first, and the one found kept there.
#[inline(always)]
fn locate(breaks: &[f64], t: f64, hint: &AtomicUsize) -> (usize, f64, f64) {
    let last = breaks.len() - 2;
    // (The hinted patch where it is the one the search would find: breaks strictly increase,
    // so that is the patch with breaks[k] <= t < breaks[k + 1], the end ones reaching out. A
    // NaN fails both tests and is searched for, as before. Relaxed: a patch another thread
    // found is as good a guess.)
    let h = hint.load(Ordering::Relaxed);
    let k = if h <= last && (h == 0 || breaks[h] <= t) && (h == last || t < breaks[h + 1]) {
        h
    } else {
        let k = breaks[1..=last].partition_point(|&b| b <= t);
        hint.store(k, Ordering::Relaxed);
        k
    };
    let (a, b) = (breaks[k], breaks[k + 1]);
    let scale = 1.0 / (b - a);
    (k, (t - a) * scale, scale)
}

/// The Bernstein polynomials of degree `p` (below `N`) at `s` and, up to `ORDER`, their
/// derivatives in the parameter whose patch place is `s` (`scale` = ds/dt).
#[inline(always)]
fn bernstein<const N: usize, const ORDER: usize>(p: usize, s: f64, scale: f64) -> [[f64; N]; 3] {
    let r = 1.0 - s;
    let mut out = [[0.0f64; N]; 3];
    // Degree k from degree k - 1, from the top down; the lower degrees the derivatives need
    // kept in out[1] (p - 1) and out[2] (p - 2) on the way. (Over ranges known to the
    // compiler, cut short at the degree, so that the small sizes unroll and keep the arrays
    // in registers: the same operations in the same order. Not the largest, for degrees up
    // to 25, where the masked steps would outnumber the others.)
    let unrolled = N <= 9;
    let mut b = [0.0f64; N];
    b[0] = 1.0;
    for k in 1..N {
        if k > p {
            break;
        }
        if ORDER >= 2 && k + 1 == p {
            out[2] = b;
        }
        if ORDER >= 1 && k == p {
            out[1] = b;
        }
        b[k] = s * b[k - 1];
        if unrolled {
            for i in (1..N).rev() {
                if i < k {
                    b[i] = r * b[i] + s * b[i - 1];
                }
            }
        } else {
            for i in (1..k).rev() {
                b[i] = r * b[i] + s * b[i - 1];
            }
        }
        b[0] *= r;
    }
    if ORDER >= 2 {
        // d²/ds² B_i^p = p (p - 1) (B_{i-2}^{p-2} - 2 B_{i-1}^{p-2} + B_i^{p-2}).
        let low = out[2];
        let f = if p >= 2 { (p * (p - 1)) as f64 * scale * scale } else { 0.0 };
        for i in 0..N {
            if i > p {
                break;
            }
            let at = |j: usize| if j + 2 <= p { low[j] } else { 0.0 };
            let (a, b) = (if i >= 2 { at(i - 2) } else { 0.0 }, if i >= 1 { at(i - 1) } else { 0.0 });
            out[2][i] = f * (a - 2.0 * b + at(i));
        }
    }
    if ORDER >= 1 {
        // d/ds B_i^p = p (B_{i-1}^{p-1} - B_i^{p-1}).
        let low = out[1];
        let f = p as f64 * scale;
        for i in 0..N {
            if i > p {
                break;
            }
            let left = if i >= 1 { low[i - 1] } else { 0.0 };
            let right = if i < p { low[i] } else { 0.0 };
            out[1][i] = f * (left - right);
        }
    }
    out[0] = b;
    out
}

/// The Bernstein polynomials of degree `p` (below `N`) at `s` and their derivatives up to the
/// third in the parameter whose patch place is `s` (`scale` = ds/dt).
fn bernstein3<const N: usize>(p: usize, s: f64, scale: f64) -> [[f64; N]; 4] {
    let r = 1.0 - s;
    let mut out = [[0.0f64; N]; 4];
    // Degree k from degree k - 1; the lower degrees p - m the derivatives need kept in
    // out[m] on the way.
    let mut b = [0.0f64; N];
    b[0] = 1.0;
    for k in 1..=p {
        for m in 1..=3 {
            if k + m == p + 1 {
                out[m] = b;
            }
        }
        b[k] = s * b[k - 1];
        for i in (1..k).rev() {
            b[i] = r * b[i] + s * b[i - 1];
        }
        b[0] *= r;
    }
    // d^m/ds^m B_i^p = p (p - 1) ... (p - m + 1) Σ_n (-1)^n C(m, n) B_{i-m+n}^{p-m}.
    for m in 1..=3 {
        if m > p {
            out[m] = [0.0; N];
            continue;
        }
        let low = out[m];
        let f = (0..m).map(|t| (p - t) as f64 * scale).product::<f64>();
        let binom = [[1.0, 0.0, 0.0, 0.0], [1.0, 1.0, 0.0, 0.0], [1.0, 2.0, 1.0, 0.0], [1.0, 3.0, 3.0, 1.0]];
        for i in 0..=p {
            let mut sum = 0.0;
            for n in 0..=m {
                if i + n >= m && i + n - m <= p - m {
                    let sign = if n % 2 == 0 { 1.0 } else { -1.0 };
                    sum += sign * binom[m][n] * low[i + n - m];
                }
            }
            out[m][i] = f * sum;
        }
    }
    out[0] = b;
    out
}

/// The distinct knots over the parameter range of `count` poles (from flat knot `degree` to
/// flat knot `count`).
fn breaks(flat: &[f64], degree: usize, count: usize) -> Vec<f64> {
    let (lo, hi) = (flat[degree], flat[count]);
    let mut out: Vec<f64> = flat[degree..=count].to_vec();
    out.dedup();
    debug_assert!(out[0] == lo && out[out.len() - 1] == hi);
    out
}

fn flat_knots(kv: &KnotVector) -> Vec<f64> {
    kv.knots.iter().zip(&kv.multiplicities).flat_map(|(&k, &m)| std::iter::repeat_n(k, m)).collect()
}

/// The control points (each `stride` numbers) of the Bézier segments of the B-spline with
/// these flat knots and `count` control points, segment by segment (`degree + 1` each): knots
/// inserted until each break has the degree's multiplicity (Boehm's algorithm).
fn split(flat: &[f64], degree: usize, count: usize, points: &[f64], stride: usize) -> Vec<f64> {
    let p = degree;
    let breaks = breaks(flat, degree, count);
    let hi = breaks[breaks.len() - 1];
    // The knots and points as gap buffers: those before the place of insertion in order,
    // those after it reversed (each point's numbers kept in order), the place moving on
    // with the breaks, so that each insertion costs the degree, not the length.
    let mut knots: Vec<f64> = Vec::with_capacity(flat.len() + breaks.len() * p);
    let mut knots_after: Vec<f64> = flat[..count + p + 1].iter().rev().copied().collect();
    let mut head: Vec<f64> = Vec::with_capacity(points.len() + breaks.len() * p * stride);
    let mut after: Vec<f64> = Vec::with_capacity(points.len() + stride);
    for point in points.chunks(stride).rev() {
        after.extend_from_slice(point);
    }
    let mut fresh = vec![0.0; p * stride];
    for &t in &breaks {
        // Every knot up to t before the place.
        while knots_after.last().is_some_and(|&k| k <= t) {
            knots.push(knots_after.pop().unwrap());
        }
        let have = knots.iter().rev().take_while(|&&k| k == t).count();
        for _ in have..p {
            // The span with flat[k] <= t <= flat[k + 1] and flat[k] < flat[k + 1].
            let k = if t < hi { knots.len() - 1 } else { knots.len() - knots.iter().rev().take_while(|&&k| k == t).count() - 1 };
            let knot = |i: usize| if i < knots.len() { knots[i] } else { knots_after[knots_after.len() - 1 - (i - knots.len())] };
            // Points 0..=k before the place.
            while head.len() < (k + 1) * stride {
                let from = after.len() - stride;
                head.extend_from_slice(&after[from..]);
                after.truncate(from);
            }
            for (n, i) in (k + 1 - p..=k).enumerate() {
                let alpha = (t - knot(i)) / (knot(i + p) - knot(i));
                for c in 0..stride {
                    fresh[n * stride + c] = alpha * head[i * stride + c] + (1.0 - alpha) * head[(i - 1) * stride + c];
                }
            }
            // Points k + 1 - p..k replaced by the p new ones, point k kept after them.
            after.extend_from_slice(&head[k * stride..(k + 1) * stride]);
            head.truncate((k + 1 - p) * stride);
            head.extend_from_slice(&fresh);
            knots.push(t);
        }
    }
    let flat: Vec<f64> = knots.into_iter().chain(knots_after.into_iter().rev()).collect();
    for point in after.rchunks(stride) {
        head.extend_from_slice(point);
    }
    let points = head;
    let n = points.len() / stride;
    // Segment by segment: the points of the span starting at each break.
    let mut out = Vec::with_capacity((breaks.len() - 1) * (p + 1) * stride);
    for w in breaks.windows(2) {
        let span = flat[..n].partition_point(|&x| x <= w[0]) - 1;
        out.extend_from_slice(&points[(span - p) * stride..(span + 1) * stride]);
    }
    out
}
