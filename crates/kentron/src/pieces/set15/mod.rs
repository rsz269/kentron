//! Small geometric helpers, written in a clean room from behavioural requirements (2026-12-22).

pub type P3 = [f64; 3];

// ---------------------------------------------------------------------------------------
// S. Small helpers
// ---------------------------------------------------------------------------------------

/// S3. Where the segments `a`→`b` and `c`→`d` cross, strictly inside both: their nearest
/// points (on the lines through them) within `tolerance` of each other, each farther than
/// `tolerance` (in length) from both ends of its segment. The nearest point on `a`→`b`;
/// `None` otherwise, and for segments (nearly) parallel (the sine of their angle squared
/// below 1e-12).
pub fn segments_cross(a: P3, b: P3, c: P3, d: P3, tolerance: f64) -> Option<P3> {
    let (along_ab, length_ab) = direction(minus(b, a))?;
    let (along_cd, length_cd) = direction(minus(d, c))?;
    let near = approach(a, along_ab, c, along_cd)?;
    let inside = |travel: f64, length: f64| travel > tolerance && length - travel > tolerance;
    let crosses = near.gap <= tolerance
        && inside(near.travel[0], length_ab)
        && inside(near.travel[1], length_cd);
    crosses.then_some(near.point[0])
}

/// S4. Where two lines (a point and a direction each, directions not necessarily unit)
/// meet: the midpoint of their nearest points where those are within `tolerance`; `None`
/// for lines (nearly) parallel (as S3) or passing apart.
pub fn lines_meet(o1: P3, d1: P3, o2: P3, d2: P3, tolerance: f64) -> Option<P3> {
    let (along1, _) = direction(d1)?;
    let (along2, _) = direction(d2)?;
    let near = approach(o1, along1, o2, along2)?;
    let [p, q] = near.point;
    (near.gap <= tolerance).then(|| advance(p, minus(q, p), 0.5))
}

/// Lines whose angle has a squared sine below this count as parallel.
const PARALLEL_SINE_SQUARED: f64 = 1e-12;

/// The nearest points of two lines.
struct Approach {
    /// Signed distance from each line's origin to its nearest point.
    travel: [f64; 2],
    point: [P3; 2],
    gap: f64,
}

/// The nearest points of the lines `o + s·e` and `q + t·f` (`e`, `f` unit), or `None` where
/// they are nearly parallel.
///
/// With `n = e × f`, the nearest points differ by a multiple of `n`:
/// `s·e + m·n − t·f = q − o`. Crossing with `f` and then dotting with `n` leaves
/// `s |n|² = ((q − o) × f) · n`. The second point is the first one's projection on the
/// second line, so that rounding in `s`, which grows as the lines get closer to parallel,
/// enters the gap only scaled by the sine of their angle.
fn approach(o: P3, e: P3, q: P3, f: P3) -> Option<Approach> {
    let n = cross(e, f);
    let sine_squared = dot(n, n);
    if sine_squared < PARALLEL_SINE_SQUARED {
        return None;
    }
    let s = dot(cross(minus(q, o), f), n) / sine_squared;
    let on_first = advance(o, e, s);
    let t = dot(minus(on_first, q), f);
    let on_second = advance(q, f, t);
    Some(Approach {
        travel: [s, t],
        point: [on_first, on_second],
        gap: direction(minus(on_second, on_first)).map_or(0.0, |(_, length)| length),
    })
}

/// The unit vector along `v` and the length of `v`; `None` for the zero vector. The largest
/// component is divided out first so that squares neither overflow nor vanish.
fn direction(v: P3) -> Option<(P3, f64)> {
    let largest = v[0].abs().max(v[1].abs()).max(v[2].abs());
    if largest == 0.0 {
        return None;
    }
    let scaled = v.map(|x| x / largest);
    let norm = dot(scaled, scaled).sqrt();
    Some((scaled.map(|x| x / norm), largest * norm))
}

fn minus(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `origin + amount · along`.
fn advance(origin: P3, along: P3, amount: f64) -> P3 {
    [
        origin[0] + amount * along[0],
        origin[1] + amount * along[1],
        origin[2] + amount * along[2],
    ]
}

/// The x term, then y, then z.
fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: P3, b: P3) -> P3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
mod tests;
