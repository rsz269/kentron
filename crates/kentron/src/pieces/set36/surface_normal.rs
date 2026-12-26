use super::vector::{add_scaled, cross, length, polynomial_at, sub, unit};
use super::P3;

/// A surface near a point of its parameter rectangle.
pub trait LocalSurface {
    /// (u0, u1, v0, v1); sides may be infinite.
    fn bounds(&self) -> (f64, f64, f64, f64);
    /// Value and first derivatives: S, S_u, S_v.
    fn d1(&self, u: f64, v: f64) -> (P3, P3, P3);
}

/// Directions in which a point is approached, in units of the parameter lengths; the four diagonals come first.
const DIRECTIONS: [(f64, f64); 16] = [
    (1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0),
    (1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0),
    (1.0, 0.5), (0.5, 1.0), (-0.5, 1.0), (-1.0, 0.5),
    (-1.0, -0.5), (-0.5, -1.0), (0.5, -1.0), (1.0, -0.5),
];
/// How far away the approach starts, as a part of the parameter lengths: the next is tried when the last was too coarse.
const REACHES: [f64; 3] = [1.0 / 1024.0, 1.0 / 65536.0, 1.0 / 4194304.0];
/// The places on the way, as parts of the reach.
const PLACES: [f64; 5] = [1.0, 0.5, 0.25, 0.125, 0.0625];
/// A point is singular when |S_u × S_v| is below this part of its size one (first) reach away.
const SINGULAR: f64 = 1e-9;
/// Sine of the angle between S_u and S_v below which they count as parallel.
const PARALLEL: f64 = 1e-12;
/// Largest difference of two estimates of one limit.
const SETTLED: f64 = 1e-7;
/// Largest difference of limits that count as the same.
const SAME_NORMAL: f64 = 1e-6;
/// Number of steps in which a parameter line is followed to see whether it is all one point.
const LINE_STEPS: usize = 16;

/// The unit normal in the sense of S_u × S_v at (u, v), or its limit from within the domain where the parametrisation is singular.
///
/// `None` where that limit depends on the way the point is approached, or cannot be decided. If a whole parameter line shrinks to the
/// point, as at a pole or an apex, arriving at any place of that line is a way to approach it.
/// A point within about 1e-12 of the parameter range from a simple pole or apex gets the answer of the pole or apex.
pub fn limit_normal(surface: &dyn LocalSurface, u: f64, v: f64) -> Option<P3> {
    if !u.is_finite() || !v.is_finite() {
        return None;
    }
    let (u0, u1, v0, v1) = surface.bounds();
    let (u, v) = (u.max(u0).min(u1), v.max(v0).min(v1));
    let patch = Patch { surface, u_range: (u0, u1), v_range: (v0, v1), du: parameter_length(u0, u1, u), dv: parameter_length(v0, v1, v) };

    let here = patch.normal_vector(u, v);
    let around = patch.neighbours(u, v, REACHES[0], &DIRECTIONS[..4]);
    let size_around = largest(around.iter().map(|&(a, b)| length(patch.normal_vector(u + a, v + b))));
    if length(here) > SINGULAR * size_around {
        return Some(unit(here));
    }

    let places = patch.same_point(u, v);
    let limits = REACHES.iter().find_map(|&reach| {
        let at_places: Option<Vec<Vec<P3>>> = places.iter().map(|&(a, b)| patch.limits(a, b, reach)).collect();
        at_places.map(|limits| limits.concat())
    })?;
    if limits.iter().any(|&n| length(sub(n, limits[0])) > SAME_NORMAL) {
        return None;
    }
    let mean = unit(limits.iter().fold([0.0; 3], |sum, &n| add_scaled(sum, 1.0, n)));
    mean.iter().all(|x| x.is_finite()).then_some(mean)
}

/// The length by which steps in a parameter are measured: that of its range or, if this is infinite, the parameter itself or 1.
fn parameter_length(low: f64, high: f64, at: f64) -> f64 {
    let range = high - low;
    if range.is_finite() { range } else { at.abs().max(1.0) }
}

fn largest(sizes: impl Iterator<Item = f64>) -> f64 {
    sizes.fold(0.0, f64::max)
}

struct Patch<'a> {
    surface: &'a dyn LocalSurface,
    u_range: (f64, f64),
    v_range: (f64, f64),
    du: f64,
    dv: f64,
}

impl Patch<'_> {
    fn contains(&self, u: f64, v: f64) -> bool {
        self.u_range.0 <= u && u <= self.u_range.1 && self.v_range.0 <= v && v <= self.v_range.1
    }

    /// S_u × S_v, or zero where the two are parallel or not numbers.
    fn normal_vector(&self, u: f64, v: f64) -> P3 {
        let (_, su, sv) = self.surface.d1(u, v);
        let normal = cross(su, sv);
        if length(normal) > PARALLEL * length(su) * length(sv) { normal } else { [0.0; 3] }
    }

    /// Parameter offsets of length `reach` in those of the `directions` that stay in the domain.
    fn neighbours(&self, u: f64, v: f64, reach: f64, directions: &[(f64, f64)]) -> Vec<(f64, f64)> {
        let offsets = directions.iter().map(|&(a, b)| (a * reach * self.du, b * reach * self.dv));
        offsets.filter(|&(a, b)| self.contains(u + a, v + b)).collect()
    }

    /// (u, v), and places along the two parameter lines through it for as long as these stay at the same point in space.
    fn same_point(&self, u: f64, v: f64) -> Vec<(f64, f64)> {
        let position = |u: f64, v: f64| self.surface.d1(u, v).0;
        let centre = position(u, v);
        let around = self.neighbours(u, v, REACHES[0], &DIRECTIONS[..4]);
        let size = largest(around.iter().map(|&(a, b)| length(sub(position(u + a, v + b), centre))));
        // 1e-6 of what the first reach covers is about 1e-9 of the surface; the other part is rounding of the coordinates.
        let tolerance = 1e-6 * size + 1e-14 * length(centre);

        let mut places = vec![(u, v)];
        for (a, b) in [(self.du, 0.0), (-self.du, 0.0), (0.0, self.dv), (0.0, -self.dv)] {
            let line = (1..=LINE_STEPS).map(|i| i as f64 / LINE_STEPS as f64).map(|part| (u + part * a, v + part * b));
            places.extend(line.take_while(|&(a, b)| self.contains(a, b) && length(sub(position(a, b), centre)) <= tolerance));
        }
        places
    }

    /// The limits of the unit normal on straight ways to (u, v) in the parameter plane, extrapolated from places on them.
    /// `None` if the extrapolation does not settle, or no way has a normal.
    fn limits(&self, u: f64, v: f64, reach: f64) -> Option<Vec<P3>> {
        let ways = self.neighbours(u, v, reach, &DIRECTIONS);
        let normals: Vec<[P3; 5]> = ways.iter().map(|&(a, b)| PLACES.map(|s| self.normal_vector(u + s * a, v + s * b))).collect();
        let strongest = largest(normals.iter().map(|way| length(way[4])));
        let mut limits = Vec::new();
        // On a way along which the surface is singular throughout there is only noise.
        for way in normals.iter().filter(|way| length(way[4]) > 1e-8 * strongest) {
            let directions = way.map(unit);
            let limit = polynomial_at(&directions, &PLACES, 0.0).0;
            let check = polynomial_at(&directions[1..], &PLACES[1..], 0.0).0;
            if !(length(sub(limit, check)) < SETTLED) {
                return None;
            }
            limits.push(unit(limit));
        }
        if limits.is_empty() { None } else { Some(limits) }
    }
}
