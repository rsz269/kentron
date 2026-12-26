//! Pieces: derivatives of rational and B-spline surfaces,
//! a squared-distance envelope and two small constructions, written in a clean room from behavioural requirements
//! (2026-12-22).


mod spline;

// The tests index derivative tables by order, as the formulas do.
#[cfg(test)]
#[allow(clippy::needless_range_loop)]
mod tests;

pub type P3 = [f64; 3];

// ---------------------------------------------------------------------------------------
// D. Derivatives of surfaces
// ---------------------------------------------------------------------------------------
//
// A rational surface S(u, v) = A(u, v)/w(u, v), with A = (w x, w y, w z) the homogeneous
// numerator; S(k, l) is ∂^(k+l) S / ∂u^k ∂v^l.

/// D1. The derivatives `S(k, l)` for `k + l ≤ total` of a rational surface, from the
/// homogeneous derivatives `h[k][l] = (A(k, l), w(k, l))` for `k + l ≤ total` (rows of
/// `h` at least `total + 1` long in both indices; entries beyond `total` ignored). The
/// result has the same shape, with zeros for `k + l > total`. `w(0, 0)` is not zero.
pub fn rational_derivatives(h: &[Vec<[f64; 4]>], total: usize) -> Vec<Vec<P3>> {
    let mut out = vec![vec![[0.0; 3]; total + 1]; total + 1];
    for (k, row) in out.iter_mut().enumerate() {
        for (l, s) in row.iter_mut().enumerate().take(total + 1 - k) {
            let [x, y, z, _] = h[k][l];
            *s = [x, y, z];
        }
    }
    spline::divide_by_weight(&mut out, [total, total], total, [total, total], |k, l| h[k][l][3]);
    out
}

/// D2. The derivatives `S(k, l)` for `k ≤ ku`, `l ≤ kv`, `k + l ≤ total` (zeros elsewhere,
/// the result `(ku + 1) × (kv + 1)`) at `(u, v)` of the B-spline surface of degrees `pu`,
/// `pv`, flat knot vectors `u_knots`, `v_knots` (non-decreasing, each knot repeated by its
/// multiplicity, `poles.len() + pu + 1` and `poles[0].len() + pv + 1` long), poles
/// `poles[i][j]` (i along u) and, if rational, `weights[i][j]` (positive). The surface is
/// defined over `[u_knots[pu], u_knots[len − pu − 1]]` (likewise v); at an inner knot the
/// span starting there is used; outside the range, the polynomial of the nearest end span
/// is continued. Derivatives of an order above the degree in a direction are zero for a
/// non-rational surface.
#[allow(clippy::too_many_arguments)]
pub fn surface_derivatives(u_knots: &[f64], v_knots: &[f64], pu: usize, pv: usize, poles: &[Vec<P3>], weights: Option<&[Vec<f64>]>, u: f64, v: f64, ku: usize, kv: usize, total: usize) -> Vec<Vec<P3>> {
    let mut out = vec![vec![[0.0; 3]; kv + 1]; ku + 1];

    // Orders the (homogeneous) polynomial can have, and the caller wants.
    let du = ku.min(pu).min(total);
    let dv = kv.min(pv).min(total);

    let su = spline::span_at(u_knots, pu, u);
    let sv = spline::span_at(v_knots, pv, v);

    let (mut near_u, mut far_u) = ([0.0; spline::ROOM], Vec::new());
    let (mut near_v, mut far_v) = ([0.0; spline::ROOM], Vec::new());
    let bu = spline::room(&mut near_u, &mut far_u, (du + 1) * (pu + 1));
    let bv = spline::room(&mut near_v, &mut far_v, (dv + 1) * (pv + 1));
    super::set44::basis(u_knots, pu, su, u, du, bu);
    super::set44::basis(v_knots, pv, sv, v, dv, bv);

    let (mut near_w, mut far_w) = ([0.0; spline::ROOM], Vec::new());
    let weight_len = if weights.is_some() { (du + 1) * (dv + 1) } else { 0 };
    let wd = spline::room(&mut near_w, &mut far_w, weight_len);

    for i in 0..=pu {
        let index = su - pu + i;
        let points = &poles[index][sv - pv..=sv];
        let row_weights = weights.map(|w| &w[index][sv - pv..=sv]);
        for l in 0..=dv {
            let across = &bv[l * (pv + 1)..(l + 1) * (pv + 1)];
            let mut q = [0.0; 4];
            match row_weights {
                None => {
                    for (n, p) in across.iter().zip(points) {
                        q[0] += n * p[0];
                        q[1] += n * p[1];
                        q[2] += n * p[2];
                    }
                }
                Some(ws) => {
                    for ((n, p), w) in across.iter().zip(points).zip(ws) {
                        let nw = n * w;
                        q[0] += nw * p[0];
                        q[1] += nw * p[1];
                        q[2] += nw * p[2];
                        q[3] += nw;
                    }
                }
            }
            for k in 0..=du.min(total - l) {
                let n = bu[k * (pu + 1) + i];
                let s = &mut out[k][l];
                s[0] += n * q[0];
                s[1] += n * q[1];
                s[2] += n * q[2];
                if row_weights.is_some() {
                    wd[k * (dv + 1) + l] += n * q[3];
                }
            }
        }
    }

    if weights.is_some() {
        spline::divide_by_weight(&mut out, [ku, kv], total, [du, dv], |k, l| wd[k * (dv + 1) + l]);
    }
    out
}

// ---------------------------------------------------------------------------------------
// E. A squared-distance envelope (the distance transform by the lower envelope of parabolas:
// A. Meijster, J. B. T. M. Roerdink, W. H. Hesselink, "A General Algorithm for Computing
// Distance Transforms in Linear Time", 2000)
// ---------------------------------------------------------------------------------------

/// "None here": larger than any distance.
pub const FAR: u32 = u32::MAX;

/// A parabola of the envelope: it is the lowest from cell `from` on, up to where the next
/// one's reign begins.
struct Reign {
    site: usize,
    from: usize,
}

/// `(q − site)² + height`; the square is right whichever of the two is larger, since the
/// wrapped difference is the true one modulo 2^64.
#[inline]
fn parabola(site: usize, height: u32, q: usize) -> u64 {
    let away = (q as u64).wrapping_sub(site as u64);
    away.wrapping_mul(away).wrapping_add(height as u64)
}

/// E1. `out[q] = min over p of (q − p)² + f[p]` for every q in `0..f.len()`, over the `p`
/// with `f[p] ≠ FAR`; FAR where there is none, or where the minimum does not fit below FAR.
/// `out` is cleared and filled. In time linear in `f.len()`.
pub fn envelope(f: &[u32], out: &mut Vec<u32>) {
    let n = f.len();
    out.clear();
    out.resize(n, FAR);

    // Of two parabolas, the one with its apex further right, once below the other, stays
    // below: its excess over the other falls linearly with q. So a newcomer takes over a
    // tail of the row, removing every reign it already beats at that reign's first cell.
    let mut reigns: Vec<Reign> = Vec::new();
    for (p, &height) in f.iter().enumerate() {
        if height == FAR {
            continue;
        }
        let mut from = 0;
        while let Some(top) = reigns.last() {
            let rival = f[top.site];
            if parabola(p, height, top.from) <= parabola(top.site, rival, top.from) {
                reigns.pop();
                continue;
            }
            // At q = p + x the newcomer is lower where 2·x·gap > height − rival − gap².
            let gap = (p - top.site) as i64;
            let excess = height as i64 - rival as i64 - gap.saturating_mul(gap);
            from = (p as i64 + excess.div_euclid(2 * gap) + 1) as usize;
            break;
        }
        if from < n {
            reigns.push(Reign { site: p, from });
        }
    }

    // The reigns tile the row; hand out the cells from the right end.
    let mut end = n;
    while let Some(Reign { site, from }) = reigns.pop() {
        let height = f[site];
        for (q, cell) in (from..end).zip(&mut out[from..end]) {
            *cell = parabola(site, height, q).min(FAR as u64) as u32;
        }
        end = from;
    }
}

// ---------------------------------------------------------------------------------------
// S. Small rules
// ---------------------------------------------------------------------------------------

/// S2. The plane `a x + b y + c z + d = 0`, as (the point on it closest to the origin,
/// unit normal along `(a, b, c)`). `None` where `(a, b, c)` has length at most 1e-300 or a
/// coefficient is not finite.
pub fn plane_from_equation(a: f64, b: f64, c: f64, d: f64) -> Option<(P3, P3)> {
    if ![a, b, c, d].iter().all(|x| x.is_finite()) {
        return None;
    }
    let along = [a, b, c];
    let largest = along.iter().map(|x| x.abs()).fold(0.0_f64, f64::max);
    if largest == 0.0 {
        return None;
    }
    // Scale by `largest` so squaring cannot overflow or underflow.
    let shape = along.map(|x| x / largest);
    let length = shape.iter().map(|x| x * x).sum::<f64>().sqrt();
    if length <= 1e-300 / largest {
        return None;
    }
    let normal = shape.map(|x| x / length);
    let offset = -(d / largest) / length;
    let point = normal.map(|x| x * offset);
    Some((point, normal))
}

