//! A safeguarded zero finder, a normal carried by two reflections, curvatures, the signed
//! distance to a polygon, and where mitred fillets turn round a concave edge, written in a
//! clean room from behavioural requirements (2026-12-21).

mod space;
#[cfg(test)]
mod tests;

use space::{along, cross, dot, size_and_direction, sub};

pub type V3 = [f64; 3];
pub type P2 = [f64; 2];

// ---------------------------------------------------------------------------------------
// T. Roots, frames, curvature, polygons
// ---------------------------------------------------------------------------------------

/// T2. A curve frame's normal carried along a step. `n0` is the normal at a point `p0`
/// with unit tangent `t0`; `chord = p1 − p0`; `t1` the unit tangent at `p1`. Reflect `n0`
/// and `t0` in the plane perpendicular to `chord` (through the chord's midpoint; as
/// directions only its normal matters), then reflect both results in the plane
/// perpendicular to `t1 − t0′` (`t0′` the reflected `t0`), which takes `t0′` onto `t1`;
/// return the twice-reflected `n0`. Where the chord or `t1 − t0′` is too short to give a
/// plane (relative to the vectors' sizes, at the rounding level), skip that reflection. (The
/// double reflection method: W. Wang, B. Jüttler, D. Zheng, Y. Liu, *Computation of
/// Rotation Minimizing Frames*, ACM Transactions on Graphics 27(1), 2008.)
pub fn carried_normal(chord: V3, t0: V3, n0: V3, t1: V3) -> V3 {
    let (step, step_direction) = size_and_direction(chord);
    let (tangent, normal) = if step > f64::EPSILON {
        (mirrored(t0, step_direction), mirrored(n0, step_direction))
    } else {
        (t0, n0)
    };
    // Both tangents are unit vectors, so an absolute threshold is a relative one.
    let (turn, turn_direction) = size_and_direction(sub(t1, tangent));
    if turn > 8.0 * f64::EPSILON {
        mirrored(normal, turn_direction)
    } else {
        normal
    }
}

/// `v` reflected in the plane with unit normal `axis`.
fn mirrored(v: V3, axis: V3) -> V3 {
    along(v, -2.0 * dot(v, axis), axis)
}

/// Principal curvatures of a surface at a point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Curvatures {
    pub max: f64,
    pub min: f64,
    /// Unit tangent directions (in space) of the two.
    pub max_direction: V3,
    pub min_direction: V3,
    pub mean: f64,
    pub gaussian: f64,
}

/// T3. The unit normal and the principal curvatures at a point of a surface from its
/// derivatives there: `du = S_u`, `dv = S_v`, `duu`, `duv`, `dvv`.
///
/// - The normal is `S_u × S_v` normalised; `None` (and no curvatures) where `|S_u|` or
///   `|S_v|` is not above `tolerance`, or `|S_u × S_v|` is not above `tolerance` times
///   `|S_u|·|S_v|` (parallel).
/// - Curvatures from the first and second fundamental forms, signed along that normal:
///   positive where the surface bends towards the normal (a sphere's inside, its normal
///   pointing in, has curvature `+1/r`). `max ≥ min`; `mean = (max + min)/2`,
///   `gaussian = max·min`; directions are unit tangent vectors in space, perpendicular to
///   each other where the curvatures differ.
/// - Where the surface bends alike all ways (the two equal, to rounding): both are that value,
///   and the directions are any two square to each other (set 40's `level_directions`).
pub fn normal_and_curvatures(du: V3, dv: V3, duu: V3, duv: V3, dvv: V3, tolerance: f64) -> (Option<V3>, Option<Curvatures>) {
    let (lu, u) = size_and_direction(du);
    let (lv, v) = size_and_direction(dv);
    let least = tolerance.max(0.0);
    if !(lu > least && lv > least) {
        return (None, None);
    }
    let (sine, n) = size_and_direction(cross(u, v));
    if sine <= least {
        return (None, None);
    }
    let cosine = dot(u, v);

    // The second fundamental form on the unit vectors u and v ...
    let on_uu = dot(duu, n) / lu / lu;
    let on_uv = dot(duv, n) / lu / lv;
    let on_vv = dot(dvv, n) / lv / lv;
    // ... and on the orthonormal pair u, w with w = (v − cosine·u)/sine, where the first
    // form is the identity and the shape operator is the symmetric matrix [p q; q s].
    let w = cross(n, u);
    let p = on_uu;
    let q = (on_uv - cosine * on_uu) / sine;
    let s = (on_vv - 2.0 * cosine * on_uv + cosine * cosine * on_uu) / sine / sine;

    // In the direction at angle φ from u the curvature is
    // centre + half_difference·cos 2φ + q·sin 2φ.
    let centre = 0.5 * p + 0.5 * s;
    let half_difference = 0.5 * p - 0.5 * s;
    let radius = half_difference.hypot(q);
    if !(centre.is_finite() && radius.is_finite()) {
        return (Some(n), None);
    }

    // The rounding error p, q and s can carry: that of each term before any cancellation,
    // times 1/sine for the error of the normal itself.
    let size_uu = size_and_direction(duu).0 / lu / lu;
    let size_uv = size_and_direction(duv).0 / lu / lv;
    let size_vv = size_and_direction(dvv).0 / lv / lv;
    let c = cosine.abs();
    let terms = size_uu + (size_uv + c * size_uu) / sine + (size_vv + 2.0 * c * size_uv + c * c * size_uu) / sine / sine;
    let noise = 32.0 * f64::EPSILON * terms / sine;

    let (max, min, max_direction, min_direction) = if radius <= noise {
        let (first, second) = crate::pieces::set40::level_directions(du, dv, n);
        (centre, centre, first, second)
    } else {
        let (sin, cos) = (0.5 * q.atan2(half_difference)).sin_cos();
        let in_plane = |x: f64, y: f64| size_and_direction([x * u[0] + y * w[0], x * u[1] + y * w[1], x * u[2] + y * w[2]]).1;
        (centre + radius, centre - radius, in_plane(cos, sin), in_plane(-sin, cos))
    };
    let curvatures = Curvatures { max, min, max_direction, min_direction, mean: (max + min) / 2.0, gaussian: max * min };
    (Some(n), Some(curvatures))
}

/// T4. The signed distance from `p` to the closed polygon `outline` (its vertices in order;
/// the side from the last back to the first included): the distance to the nearest point
/// of its sides, positive where `p` is inside (the polygon winds round it an odd number of
/// times), negative outside, 0 on a side.
pub fn polygon_depth(outline: &[P2], p: P2) -> f64 {
    // (Inside or out by the clean-room winding number of the kernel's third set.)
    let inside = crate::pieces::set3::winding(outline, p) % 2 != 0;
    let distance = unsigned_depth(outline, p);
    if inside || distance == 0.0 { distance } else { -distance }
}

/// The distance from `p` to the outline's sides.
fn unsigned_depth(outline: &[P2], p: P2) -> f64 {
    let (depth, reach) = depth_seen_from(outline, |q| [q[0] - p[0], q[1] - p[1]]);
    if (1e-70..=1e70).contains(&reach) || reach == 0.0 {
        return depth;
    }
    // Squares and products may have over- or underflowed: measure again in units of the
    // outline's own reach.
    if reach < 1.0 {
        depth_seen_from(outline, |q| [(q[0] - p[0]) / reach, (q[1] - p[1]) / reach]).0 * reach
    } else {
        let unit = reach.min(f64::MAX);
        let quarter = 0.25 * unit;
        let seen = |q: f64, from: f64| (0.25 * q - 0.25 * from) / quarter;
        depth_seen_from(outline, |q| [seen(q[0], p[0]), seen(q[1], p[1])]).0 * unit
    }
}

/// The distance from the origin to the outline as placed by `place`, and the largest
/// absolute coordinate met. An outline without vertices is infinitely far away (and,
/// winding round nothing, outside).
fn depth_seen_from(outline: &[P2], place: impl Fn(P2) -> P2) -> (f64, f64) {
    let Some(&last) = outline.last() else {
        return (f64::INFINITY, 0.0);
    };
    let mut nearest_squared = f64::INFINITY;
    let mut reach = 0.0_f64;
    let mut from = place(last);
    for &vertex in outline {
        let to = place(vertex);
        reach = reach.max(to[0].abs()).max(to[1].abs());
        nearest_squared = nearest_squared.min(to[0] * to[0] + to[1] * to[1]);

        // Between the side's ends, the distance is that to its line, measured from the
        // nearer end to keep the products small.
        let side = [to[0] - from[0], to[1] - from[1]];
        let side_squared = side[0] * side[0] + side[1] * side[1];
        let foot = -(from[0] * side[0] + from[1] * side[1]);
        if foot > 0.0 && foot < side_squared {
            let end = if foot + foot > side_squared { to } else { from };
            let area = end[0] * side[1] - end[1] * side[0];
            nearest_squared = nearest_squared.min(area * area / side_squared);
        }

        from = to;
    }
    (nearest_squared.sqrt(), reach)
}

// ---------------------------------------------------------------------------------------
// U. Rounded corners where two fillets turn round a concave edge
// ---------------------------------------------------------------------------------------

/// A straight edge of a solid where two faces meet, as the rounding code sees it.
#[derive(Clone, Debug, PartialEq)]
pub struct Corner {
    /// Its two end points (end 0 and end 1).
    pub ends: [V3; 2],
    /// Unit vectors from the edge into each of its two faces, perpendicular to the edge.
    pub into: [V3; 2],
    /// For each face, the outward unit normal (away from the solid's material) if the face
    /// is a plane, `None` otherwise.
    pub planes: [Option<V3>; 2],
    /// True if the material lies between the faces on the side of the smaller angle (a
    /// convex edge, which a fillet rounds by removing material).
    pub convex: bool,
}

/// A concave-pivot corner where a rolling ball transitions between two equal-radius fillets.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RollingCorner {
    /// Index of the first fillet in the input slice.
    pub first_fillet: usize,
    /// End index (`0` or `1`) of the first fillet meeting the corner vertex.
    pub first_end: usize,
    /// Index of the second fillet in the input slice (`second_fillet > first_fillet`).
    pub second_fillet: usize,
    /// End index (`0` or `1`) of the second fillet meeting the corner vertex.
    pub second_end: usize,
    /// Corner vertex on the shared cap plane where the pivot edge begins.
    pub pivot_origin: V3,
    /// Unit direction along the pivot edge, oriented so that a right-hand rotation by
    /// `sweep_angle` carries the first fillet's rolling-ball center ray to the second's.
    pub pivot_axis: V3,
    /// Angle in `(0, 2π)` swept by the rolling-ball center around the pivot edge.
    pub sweep_angle: f64,
}

/// U1. Rolling-ball corner detection where two fillets turn round a concave pivot edge.
///
/// `fillets[i] = (corner, radius)` are straight convex edges rounded by constant-radius
/// fillets, and `mitred[i][e]` records `Some((vertex, normal))` when end `e` of fillet `i`
/// meets another fillet at a concave corner vertex on a shared planar cap (or `None`
/// otherwise). `edges_at(p)` returns the solid's straight edges incident to `p`.
///
/// A ball of radius `r` tangent to a shared planar cap and a wall plane has its center at
/// distance `r` inward from both the cap and the wall. When two convex fillets `i < j` of
/// equal radius `r` meet at a mitred vertex `V`, share a planar cap, and have planar walls
/// perpendicular to that cap meeting along a concave pivot edge of length at least `r`, the
/// ball center swings on a circular arc of radius `r` about the pivot edge from the first
/// fillet's center ray to the second's.
///
/// For each qualifying pair (ordered by increasing `(first_fillet, second_fillet)`), the
/// center rays are computed by projecting each inward wall normal onto the cap plane, and
/// the pivot axis is oriented from their cross product so that `sweep_angle` lies in
/// `(0, 2π)`.
pub fn turning_corners(
    fillets: &[(Corner, f64)],
    mitred: &[[Option<(V3, V3)>; 2]],
    edges_at: &dyn Fn(V3) -> Vec<Corner>,
) -> Vec<RollingCorner> {
    let mut corners = Vec::new();
    for (first_fillet, ((corner_a, radius_a), ends_a)) in fillets.iter().zip(mitred).enumerate() {
        for (second_fillet, ((corner_b, radius_b), ends_b)) in fillets.iter().zip(mitred).enumerate().skip(first_fillet + 1) {
            let equal_radius = *radius_a > 0.0 && (radius_a - radius_b).abs() <= ROUNDING * radius_a;
            if !(corner_a.convex && corner_b.convex && equal_radius) {
                continue;
            }
            for (first_end, mitre_a) in ends_a.iter().enumerate() {
                for (second_end, mitre_b) in ends_b.iter().enumerate() {
                    let (Some((vertex_a, _)), Some((vertex_b, _))) = (mitre_a, mitre_b) else {
                        continue;
                    };
                    if !same_point(*vertex_a, *vertex_b, *radius_a) {
                        continue;
                    }
                    if let Some((pivot_axis, sweep_angle)) =
                        rolling_sweep_at(*vertex_a, corner_a, corner_b, *radius_a, edges_at)
                    {
                        corners.push(RollingCorner {
                            first_fillet,
                            first_end,
                            second_fillet,
                            second_end,
                            pivot_origin: *vertex_a,
                            pivot_axis,
                            sweep_angle,
                        });
                    }
                }
            }
        }
    }
    corners
}

/// Relative tolerance for comparing unit vectors, radii, and vertex positions computed from
/// the same solid.
const ROUNDING: f64 = 1e-9;

fn same_point(p: V3, q: V3, radius: f64) -> bool {
    let scale = p.iter().fold(radius, |m, c| m.max(c.abs()));
    size_and_direction(sub(p, q)).0 <= ROUNDING * scale
}

fn same_direction(p: V3, q: V3) -> bool {
    size_and_direction(sub(p, q)).0 <= ROUNDING
}

/// Projects the inward normal of a wall plane (`-wall_normal`) onto the shared cap plane
/// (orthogonal to `cap_normal`) and returns the resulting unit center ray.
fn cap_plane_center_ray(wall_normal: V3, cap_normal: V3) -> Option<V3> {
    let inward = [-wall_normal[0], -wall_normal[1], -wall_normal[2]];
    let projected = along(inward, -dot(inward, cap_normal), cap_normal);
    let (length, ray) = size_and_direction(projected);
    (length > ROUNDING).then_some(ray)
}

/// Computes the oriented pivot axis and sweep angle in `(0, 2π)` for a rolling ball of
/// `radius` swinging at `vertex` from `first` to `second`, if a shared planar cap,
/// perpendicular walls, and a concave pivot edge of length at least `radius` exist.
fn rolling_sweep_at(
    vertex: V3,
    first: &Corner,
    second: &Corner,
    radius: f64,
    edges_at: &dyn Fn(V3) -> Vec<Corner>,
) -> Option<(V3, f64)> {
    let ([Some(a0), Some(a1)], [Some(b0), Some(b1)]) = (first.planes, second.planes) else {
        return None;
    };
    // Candidate (cap_a, wall_a, cap_b, wall_b) assignments from the two faces of each fillet.
    let pairings = [(a0, a1, b0, b1), (a0, a1, b1, b0), (a1, a0, b0, b1), (a1, a0, b1, b0)];
    let perpendicular = |wall: V3, cap: V3| dot(wall, cap).abs() <= ROUNDING;
    let mut valid_pairings = pairings
        .into_iter()
        .filter(|&(cap_a, wall_a, cap_b, wall_b)| {
            same_direction(cap_a, cap_b) && perpendicular(wall_a, cap_a) && perpendicular(wall_b, cap_a)
        })
        .peekable();
    valid_pairings.peek()?;

    let incident_edges = edges_at(vertex);
    valid_pairings.find_map(|(cap, wall_a, _, wall_b)| {
        let pivot_dir = incident_edges
            .iter()
            .find_map(|edge| concave_pivot_direction(edge, vertex, cap, [wall_a, wall_b], radius))?;
        let ray_a = cap_plane_center_ray(wall_a, cap)?;
        let ray_b = cap_plane_center_ray(wall_b, cap)?;
        let swing = cross(ray_a, ray_b);
        let (sin_sweep, _) = size_and_direction(swing);
        if sin_sweep <= ROUNDING {
            return None;
        }
        // The ball center sits at distance `radius` along `ray_a` then `ray_b` from the
        // pivot line; for a concave notch between the walls, the sweep from `ray_a` to
        // `ray_b` is the minor angle in `(0, π) ⊂ (0, 2π)`.
        let sweep_angle = sin_sweep.atan2(dot(ray_a, ray_b));
        let pivot_axis = if dot(swing, pivot_dir) < 0.0 {
            [-pivot_dir[0], -pivot_dir[1], -pivot_dir[2]]
        } else {
            pivot_dir
        };
        (sweep_angle > 0.0).then_some((pivot_axis, sweep_angle))
    })
}

/// Returns the unit direction of `edge` away from `vertex` if it is a concave pivot edge
/// between `walls`, running perpendicular to `cap_normal` into the material for at least
/// `radius`.
fn concave_pivot_direction(edge: &Corner, vertex: V3, cap_normal: V3, walls: [V3; 2], radius: f64) -> Option<V3> {
    let (Some(f0), Some(f1)) = (edge.planes[0], edge.planes[1]) else {
        return None;
    };
    let matches_walls = (same_direction(f0, walls[0]) && same_direction(f1, walls[1]))
        || (same_direction(f0, walls[1]) && same_direction(f1, walls[0]));
    if edge.convex || !matches_walls {
        return None;
    }
    let other_end = if same_point(vertex, edge.ends[0], radius) {
        edge.ends[1]
    } else if same_point(vertex, edge.ends[1], radius) {
        edge.ends[0]
    } else {
        return None;
    };
    let (length, direction) = size_and_direction(sub(other_end, vertex));
    let scale = vertex.iter().chain(&other_end).fold(radius, |m, c| m.max(c.abs()));
    let slack = ROUNDING * scale;
    // The pivot runs along `-cap_normal` (inward from the shared cap plane).
    let inward_from_cap = size_and_direction(along(direction, 1.0, cap_normal)).0 * length <= slack.max(ROUNDING * length);
    (inward_from_cap && length >= radius - slack).then_some(direction)
}
