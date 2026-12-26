//! Card 3: the direction from which a hole is seen as a height field.

use super::vector::{cross, dot, length, minus, plane_axes, plus, times, unit, vector_area};
use super::P3;

type P2 = [f64; 2];

/// Heights below this fraction of the rim's size count as a flat rim.
const FLAT: f64 = 1e-9;
/// How many directions of a half sphere are tried, first coarsely, then finely.
const DIRECTIONS: [usize; 2] = [2_000, 10_000];
/// The work a search may take, whatever the rim: a fixed part and one for each point, in units of about 5 ns. Counted rather than
/// timed, so that the same rim always gets the same answer.
const EFFORT: [u64; 2] = [1_600_000, 2_600];
/// Into how many stretches a rim of more points is divided for a first, rough look.
const STRETCHES: usize = 48;
/// A box along the rim's own axes is kept while it is at most this much larger than the best box round all points.
const BOX_SLACK: f64 = 1.25;

/// The direction to look at a hole from: unit, mutually perpendicular (across, up, normal), across × up = normal.
///
/// Seen from the tip of `normal` the rim runs counter-clockwise and does not meet itself; among such directions it is one from
/// which the rim looks wide. A flat rim gives its own plane. `extra` only influences `across` and `up`, which lie along a
/// close-fitting box, `across` along its longer side.
/// `None` for a rim without area, a number that is not finite, or if no direction was found from which the rim does not meet
/// itself; the search is bounded, so that a rim with very few such directions may be refused.
pub fn facing(outline: &[P3], extra: &[P3]) -> Option<[P3; 3]> {
    let (rim, extra, blur) = at_unit_size(outline, extra)?;
    let area = vector_area(&rim);
    let perimeter: f64 = (0..rim.len()).map(|i| length(minus(rim[(i + 1) % rim.len()], rim[i]))).sum();
    if length(area) <= perimeter * blur {
        return None;
    }
    let widest = unit(area);
    let flat = rim.iter().all(|p| dot(minus(*p, rim[0]), widest).abs() <= FLAT + blur);
    let mut unused = u64::MAX;
    let normal = match look(&rim, widest, blur, &mut unused) {
        View::Clear => widest,
        // A flat rim that meets itself does so from everywhere.
        _ if flat => return None,
        _ => {
            let effort = EFFORT[0] + EFFORT[1] * rim.len() as u64;
            unfolding_direction(&rim, widest, blur, effort.saturating_sub(u64::MAX - unused))?
        }
    };
    let across = box_axis(&rim, &extra, normal);
    Some([across, unit(cross(normal, across)), normal])
}

/// The points moved to the origin and scaled by the rim's size, repeated rim points dropped, and the distance within which
/// points cannot be told apart. `None` if there is no such scale.
fn at_unit_size(outline: &[P3], extra: &[P3]) -> Option<(Vec<P3>, Vec<P3>, f64)> {
    let origin = *outline.first()?;
    let largest = |points: &[P3], from: P3| points.iter().flat_map(|p| minus(*p, from)).fold(0.0, |m: f64, x| m.max(x.abs()));
    if !outline.iter().chain(extra).flatten().all(|x| x.is_finite()) {
        return None;
    }
    let size = largest(outline, origin);
    if size <= 0.0 || !size.is_finite() {
        return None;
    }
    let scaled = |points: &[P3]| -> Vec<P3> { points.iter().map(|p| minus(*p, origin).map(|x| x / size)).collect() };
    let blur = 1e-12 + 4.0 * f64::EPSILON * (largest(outline, [0.0; 3]) / size);
    let mut rim = scaled(outline);
    rim.dedup_by(|next, kept| length(minus(*next, *kept)) <= blur);
    while rim.len() > 1 && length(minus(rim[rim.len() - 1], rim[0])) <= blur {
        rim.pop();
    }
    let extra = scaled(extra);
    let usable = rim.len() >= 3 && blur < 1e-3 && extra.iter().flatten().all(|x| x.is_finite());
    usable.then_some((rim, extra, blur))
}

/// A direction from which the rim does not meet itself, amid others like it; the search goes from `widest` outward, that is from
/// the largest seen area to none, until `effort` is used up.
fn unfolding_direction(rim: &[P3], widest: P3, blur: f64, mut effort: u64) -> Option<P3> {
    let side = rim_axis(rim, widest);
    let other = cross(widest, side);
    // Sides or stretches found meeting from one direction often meet from others too; those that do move up in their list.
    let mut suspects: Vec<(usize, usize)> = Vec::new();
    let mut stretches = Stretches::new(rim);
    let is_divided = !stretches.pairs.is_empty();
    // Unless thorough, a direction is also passed over if a rough look leaves it in doubt.
    let mut is_clear = |direction: P3, thorough: bool| {
        if effort == 0 {
            return false;
        }
        let axes = plane_axes(direction);
        if stretches.meet(axes, blur, thorough, &mut effort) {
            return false;
        }
        let seen = |i: usize| [dot(rim[i], axes[0]), dot(rim[i], axes[1])];
        let found = suspects.iter().position(|&(i, j)| clash(&seen, rim.len(), i, j, blur));
        effort = effort.saturating_sub(10 + 12 * found.map_or(suspects.len(), |k| k + 1) as u64);
        if let Some(k) = found {
            suspects.swap(k, k / 2);
            return false;
        }
        match look(rim, direction, blur, &mut effort) {
            View::Clear => true,
            View::Undecided => false,
            View::Clash(i, j) => {
                if suspects.len() > (rim.len() / 4).min(64) {
                    suspects.pop();
                }
                suspects.push((i, j));
                false
            }
        }
    };
    let [coarse, fine] = DIRECTIONS;
    for (count, thorough) in [(coarse, false), (fine, false), (coarse, true), (fine, true)] {
        if thorough && !is_divided {
            // There was no rough look, so nothing was passed over.
            break;
        }
        // Even heights and golden-angle turns cover the half sphere evenly.
        let turn = std::f64::consts::PI * (3.0 - 5f64.sqrt());
        let direction = |k: usize| {
            let height = 1.0 - (k as f64 + 0.5) / count as f64;
            let reach = (1.0 - height * height).sqrt();
            let (sin, cos) = (k as f64 * turn).sin_cos();
            unit(plus(times(widest, height), plus(times(side, reach * cos), times(other, reach * sin))))
        };
        let Some(first) = (0..count).map(direction).find(|d| is_clear(*d, thorough)) else { continue };
        let neighbourhood = (0.2 * (coarse as f64 / count as f64).sqrt()).cos();
        let mut sum = [0.0; 3];
        for near in (0..count).map(direction).filter(|d| dot(*d, first) >= neighbourhood) {
            if is_clear(near, true) {
                sum = plus(sum, near);
            }
        }
        let middle = unit(sum);
        return Some(if is_clear(middle, true) { middle } else { first });
    }
    None
}

/// The rim in a few stretches, each known to stay within some distance of the straight line between its ends.
struct Stretches {
    ends: Vec<P3>,
    bulges: Vec<f64>,
    /// Stretches that are not neighbours.
    pairs: Vec<(usize, usize)>,
}

impl Stretches {
    /// Empty for a rim of few points, where a rough look saves nothing.
    fn new(rim: &[P3]) -> Stretches {
        let count = if rim.len() > STRETCHES { STRETCHES } else { 0 };
        let first = |k: usize| k * rim.len() / count;
        let bulge = |k: usize| {
            let (a, b) = (rim[first(k)], rim[first(k + 1) % rim.len()]);
            let along = minus(b, a);
            let square = dot(along, along);
            let off_line = |p: &P3| {
                let share = if square > 0.0 { (dot(minus(*p, a), along) / square).clamp(0.0, 1.0) } else { 0.0 };
                length(minus(minus(*p, a), times(along, share)))
            };
            rim[first(k)..first(k + 1)].iter().map(off_line).fold(0.0, f64::max)
        };
        let is_apart = |i: usize, j: usize| i + 1 < j && (j + 1) % count != i;
        Stretches {
            ends: (0..count).map(|k| rim[first(k)]).collect(),
            bulges: (0..count).map(bulge).collect(),
            pairs: (0..count).flat_map(|i| (i + 1..count).map(move |j| (i, j))).filter(|&(i, j)| is_apart(i, j)).collect(),
        }
    }

    /// Whether the straight lines of two stretches cross as seen along the axes; if `surely`, whether the stretches themselves
    /// certainly do. That is so if the ends of each line also keep further from the other line than the other stretch bulges:
    /// bending both lines into the stretches then never moves one over an end of the other, so the crossing cannot vanish.
    fn meet(&mut self, axes: [P3; 2], blur: f64, surely: bool, effort: &mut u64) -> bool {
        let seen: Vec<P2> = self.ends.iter().map(|p| [dot(*p, axes[0]), dot(*p, axes[1])]).collect();
        let crossing = |&(i, j): &(usize, usize)| {
            let (a, b, c, d) = (seen[i], seen[(i + 1) % seen.len()], seen[j], seen[(j + 1) % seen.len()]);
            let clear_of = |p: P2, q: P2, r: P2, bulge: f64| distance_to_segment(p, q, r) > bulge + blur;
            lie_across(a, b, c, d)
                && lie_across(c, d, a, b)
                && (!surely
                    || clear_of(a, c, d, self.bulges[j])
                        && clear_of(b, c, d, self.bulges[j])
                        && clear_of(c, a, b, self.bulges[i])
                        && clear_of(d, a, b, self.bulges[i]))
        };
        let found = self.pairs.iter().position(crossing);
        *effort = effort.saturating_sub((seen.len() + found.map_or(self.pairs.len(), |k| k + 1)) as u64);
        if let Some(k) = found {
            self.pairs.swap(k, k / 2);
        }
        found.is_some()
    }
}

/// What a look at the rim from one direction showed.
enum View {
    Clear,
    /// Two sides, by the index of their first point, that meet.
    Clash(usize, usize),
    /// The effort was used up first.
    Undecided,
}

/// Takes `amount` off the effort left, or all of it and gives false if that is not enough.
fn spend(effort: &mut u64, amount: usize) -> bool {
    let enough = *effort >= amount as u64;
    *effort = effort.saturating_sub(amount as u64);
    enough
}

/// Whether the rim meets itself as seen along `direction`.
fn look(rim: &[P3], direction: P3, blur: f64, effort: &mut u64) -> View {
    let count = rim.len();
    if !spend(effort, 14 * count) {
        return View::Undecided;
    }
    let axes = plane_axes(direction);
    let mut seen: Vec<P2> = rim.iter().map(|p| [dot(*p, axes[0]), dot(*p, axes[1])]).collect();
    let extent = |k: usize| {
        let (low, high) = seen.iter().fold((f64::MAX, f64::MIN), |(low, high), p| (low.min(p[k]), high.max(p[k])));
        high - low
    };
    if extent(1) > extent(0) {
        seen.iter_mut().for_each(|p| p.swap(0, 1));
    }
    let at = |i: usize| seen[i];
    if let Some(i) = (0..count).find(|&i| clash(&at, count, i, i, blur)) {
        return View::Clash(i, i);
    }
    // Only sides whose ranges along the longer extent overlap can meet: each as [left, right, bottom, top], from the left.
    let range = |i: usize| {
        let (p, q) = (seen[i], seen[(i + 1) % count]);
        [p[0].min(q[0]), p[0].max(q[0]), p[1].min(q[1]), p[1].max(q[1])]
    };
    let mut sides: Vec<([f64; 4], usize)> = (0..count).map(|i| (range(i), i)).collect();
    sides.sort_by(|p, q| p.0[0].total_cmp(&q.0[0]));
    for (place, &([_, right, bottom, top], i)) in sides.iter().enumerate() {
        let (mut compared, mut examined) = (0, 0);
        for &([left, _, low, high], j) in &sides[place + 1..] {
            if left > right + blur {
                break;
            }
            compared += 1;
            if low <= top + blur && bottom <= high + blur {
                examined += 1;
                if clash(&at, count, i, j, blur) {
                    return View::Clash(i, j);
                }
            }
        }
        if !spend(effort, compared / 2 + 10 * examined) {
            return View::Undecided;
        }
    }
    View::Clear
}

/// Whether sides i and j of a closed polygon of `count` points meet other than at a shared end; for i = j, whether the side has
/// shrunk to a point.
fn clash(point: &impl Fn(usize) -> P2, count: usize, i: usize, j: usize, blur: f64) -> bool {
    let (a, b, c, d) = (point(i), point((i + 1) % count), point(j), point((j + 1) % count));
    if i == j {
        distance(a, b) <= blur
    } else if (i + 1) % count == j {
        folds_back(a, b, d, blur) || ((j + 1) % count == i && folds_back(c, a, b, blur))
    } else if (j + 1) % count == i {
        folds_back(c, a, b, blur)
    } else {
        let near = |p: P2, q: P2, r: P2| distance_to_segment(p, q, r) <= blur;
        (lie_across(a, b, c, d) && lie_across(c, d, a, b)) || near(a, c, d) || near(b, c, d) || near(c, a, b) || near(d, a, b)
    }
}

/// Whether r and s lie on different sides of the line through p and q.
fn lie_across(p: P2, q: P2, r: P2, s: P2) -> bool {
    (turn(p, q, r) > 0.0) != (turn(p, q, s) > 0.0)
}

/// Whether the path a, b, c runs back over itself at b.
fn folds_back(a: P2, b: P2, c: P2, blur: f64) -> bool {
    let backwards = (a[0] - b[0]) * (c[0] - b[0]) + (a[1] - b[1]) * (c[1] - b[1]) > 0.0;
    backwards && turn(b, a, c).abs() <= blur * distance(a, b).max(distance(b, c))
}

/// Twice the signed area of the triangle p, q, r.
fn turn(p: P2, q: P2, r: P2) -> f64 {
    (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
}

fn distance(p: P2, q: P2) -> f64 {
    ((q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1])).sqrt()
}

fn distance_to_segment(p: P2, a: P2, b: P2) -> f64 {
    let along = [b[0] - a[0], b[1] - a[1]];
    let square = along[0] * along[0] + along[1] * along[1];
    let wanted = (p[0] - a[0]) * along[0] + (p[1] - a[1]) * along[1];
    let share = if square > 0.0 { (wanted / square).clamp(0.0, 1.0) } else { 0.0 };
    distance(p, [a[0] + share * along[0], a[1] + share * along[1]])
}

/// A unit vector square to `normal` that turns with the rim: towards its first point that is well off the middle.
fn rim_axis(rim: &[P3], normal: P3) -> P3 {
    let middle = times(rim.iter().fold([0.0; 3], |sum, p| plus(sum, *p)), 1.0 / rim.len() as f64);
    let offsets = || rim.iter().map(|p| minus(*p, middle)).map(|v| minus(v, times(normal, dot(v, normal))));
    let farthest = offsets().map(length).fold(0.0, f64::max);
    let axis = unit(offsets().find(|v| length(*v) >= 0.5 * farthest).unwrap_or([0.0; 3]));
    if length(axis) > 0.5 {
        unit(minus(axis, times(normal, dot(axis, normal))))
    } else {
        plane_axes(normal)[0]
    }
}

/// The direction in the plane along which a box fits the points closely: the rim's own best box if that does for all the points.
fn box_axis(rim: &[P3], extra: &[P3], normal: P3) -> P3 {
    let x = rim_axis(rim, normal);
    let y = cross(normal, x);
    let flatten = |p: &P3| [dot(*p, x), dot(*p, y)];
    let flat_rim: Vec<P2> = rim.iter().map(flatten).collect();
    let mut angle = smallest_box(&flat_rim);
    let mut points = flat_rim.clone();
    if !extra.is_empty() {
        points.extend(extra.iter().map(flatten));
        let best = smallest_box(&points);
        if box_area(&points, angle) > BOX_SLACK * box_area(&points, best) {
            angle = best;
        }
    }
    let ([low, high], [bottom, top]) = box_sides(&points, angle);
    let (mut sin, mut cos) = angle.sin_cos();
    let (mut start, mut end) = (low, high);
    if top - bottom > (high - low) * (1.0 + FLAT) {
        (sin, cos) = (cos, -sin);
        (start, end) = (bottom, top);
    }
    // Of the two senses, the one in which the first rim point clearly off the box's middle is ahead.
    let off_middle = |p: &P2| (p[0] * cos + p[1] * sin - 0.5 * (start + end)) / (end - start);
    let ahead = flat_rim.iter().map(off_middle).find(|share| share.abs() > 0.1).map_or(1.0, f64::signum);
    unit(plus(times(x, ahead * cos), times(y, ahead * sin)))
}

/// Ranges of the points along the direction at `angle` and along the one a quarter turn on.
fn box_sides(points: &[P2], angle: f64) -> ([f64; 2], [f64; 2]) {
    let (sin, cos) = angle.sin_cos();
    let mut sides = ([f64::MAX, f64::MIN], [f64::MAX, f64::MIN]);
    for p in points {
        let (along, square) = (p[0] * cos + p[1] * sin, p[1] * cos - p[0] * sin);
        sides.0 = [sides.0[0].min(along), sides.0[1].max(along)];
        sides.1 = [sides.1[0].min(square), sides.1[1].max(square)];
    }
    sides
}

fn box_area(points: &[P2], angle: f64) -> f64 {
    let (along, square) = box_sides(points, angle);
    (along[1] - along[0]) * (square[1] - square[0])
}

/// The angle, within a quarter turn, of the smallest box round the points: the best of even steps, then narrowed down.
fn smallest_box(points: &[P2]) -> f64 {
    const STEPS: usize = 180;
    let step = std::f64::consts::FRAC_PI_2 / STEPS as f64;
    let (mut middle, mut least) = (0.0, f64::INFINITY);
    for k in 0..STEPS {
        let angle = k as f64 * step;
        let area = box_area(points, angle);
        if area < least * (1.0 - FLAT) || least.is_infinite() {
            (middle, least) = (angle, area);
        }
    }
    let (mut low, mut high) = (middle - step, middle + step);
    for _ in 0..85 {
        let third = (high - low) / 3.0;
        if box_area(points, low + third) <= box_area(points, high - third) {
            high -= third;
        } else {
            low += third;
        }
    }
    let narrowed = 0.5 * (low + high);
    if box_area(points, narrowed) <= least {
        narrowed
    } else {
        middle
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI, TAU};

    /// Points along the sides of a polygon, `per_side` to a side.
    fn along_sides(corners: &[P3], per_side: usize) -> Vec<P3> {
        let mut points = Vec::new();
        for (i, a) in corners.iter().enumerate() {
            let b = corners[(i + 1) % corners.len()];
            points.extend((0..per_side).map(|k| plus(*a, times(minus(b, *a), k as f64 / per_side as f64))));
        }
        points
    }

    fn ring(count: usize, point: impl Fn(f64) -> P3) -> Vec<P3> {
        (0..count).map(|i| point(TAU * i as f64 / count as f64)).collect()
    }

    /// Brute force: do any two sides cross properly, seen along the normal?
    fn crosses(rim: &[P3], frame: &[P3; 3]) -> bool {
        let seen: Vec<P2> = rim.iter().map(|p| [dot(*p, frame[0]), dot(*p, frame[1])]).collect();
        let n = seen.len();
        let differ = |p: P2, q: P2, r: P2, s: P2| turn(p, q, r) * turn(p, q, s) < 0.0;
        (0..n).any(|i| {
            (i + 2..n).any(|j| {
                let (a, b, c, d) = (seen[i], seen[(i + 1) % n], seen[j], seen[(j + 1) % n]);
                (j + 1) % n != i && differ(a, b, c, d) && differ(c, d, a, b)
            })
        })
    }

    /// Checks everything that must hold of any answer, and gives it.
    fn checked(rim: &[P3], extra: &[P3]) -> [P3; 3] {
        let frame = facing(rim, extra).expect("a direction");
        let [across, up, normal] = frame;
        for v in frame {
            assert!((length(v) - 1.0).abs() < 1e-12);
        }
        assert!(length(minus(cross(across, up), normal)) < 1e-12);
        assert!(dot(vector_area(rim), normal) > 0.0, "counter-clockwise");
        assert!(!crosses(rim, &frame), "the rim crosses itself");
        frame
    }

    fn moved(p: P3) -> P3 {
        // Turn about z by 0.7, about x by 1.1, scale by 3, shift.
        let (s, c) = 0.7f64.sin_cos();
        let q = [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]];
        let (s, c) = 1.1f64.sin_cos();
        [q[0], c * q[1] - s * q[2], s * q[1] + c * q[2]].map(|x| 3.0 * x)
    }

    fn rectangle() -> Vec<P3> {
        along_sides(&[[0.0; 3], [5.0, 0.0, 0.0], [5.0, 2.0, 0.0], [0.0, 2.0, 0.0]], 25)
    }

    fn c_shape() -> [P3; 8] {
        [[0.0, 0.0], [4.0, 0.0], [4.0, 1.0], [1.0, 1.0], [1.0, 3.0], [4.0, 3.0], [4.0, 4.0], [0.0, 4.0]].map(|[x, y]| [x, y, 0.0])
    }

    #[test]
    fn flat_rectangle_gives_its_plane_and_sides() {
        for extra in [vec![], vec![[2.0, 1.0, 40.0]], vec![[2.5, 1.0, -3.0], [1.0, 0.5, 7.0]]] {
            let [across, _, normal] = checked(&rectangle(), &extra);
            assert!(length(minus(normal, [0.0, 0.0, 1.0])) < 1e-12);
            assert!((across[0].abs() - 1.0).abs() < 1e-12, "{across:?}");
        }
        let mut backwards = rectangle();
        backwards.reverse();
        assert!(length(minus(checked(&backwards, &[])[2], [0.0, 0.0, -1.0])) < 1e-12);
    }

    #[test]
    fn moving_the_points_moves_the_answer() {
        let mut rim = along_sides(&[[0.0; 3], [6.0, 0.0, 0.5], [6.0, 2.0, 0.0], [2.0, 2.0, 0.3], [2.0, 4.0, 0.0], [0.0, 4.0, 0.0]], 12);
        let extra = [[1.0, 1.0, 2.0]];
        let plain = checked(&rim, &extra);
        rim.iter_mut().for_each(|p| *p = plus(moved(*p), [100.0, -20.0, 7.0]));
        let turned = checked(&rim, &[plus(moved(extra[0]), [100.0, -20.0, 7.0])]);
        for (before, after) in plain.iter().zip(turned) {
            assert!(length(minus(times(moved(*before), 1.0 / 3.0), after)) < 1e-9);
        }
    }

    #[test]
    fn far_extra_points_do_not_tilt_the_view() {
        let rim = ring(200, |a| [0.1 * a.cos(), 0.1 * a.sin(), 0.02 * (2.0 * a).cos()]);
        let alone = checked(&rim, &[])[2];
        let with_extra = checked(&rim, &[[50.0, 0.0, 80.0], [-3.0, 9.0, 1.0]])[2];
        assert_eq!(alone, with_extra);
    }

    #[test]
    fn saddles_caps_and_cylinder_patches_unfold() {
        checked(&ring(300, |a| [a.cos(), a.sin(), 3.0 * (2.0 * a).cos()]), &[]);
        // A wavy rim on a sphere, beyond the equator in places.
        checked(&ring(400, |a| {
            let polar = 1.5 + 0.2 * (3.0 * a).cos();
            [polar.sin() * a.cos(), polar.sin() * a.sin(), polar.cos()]
        }), &[]);
        // A patch round 160 degrees of a cylinder, much taller at one end.
        let on_cylinder = |corner: &P3| [corner[0].cos(), corner[0].sin(), corner[1]];
        let flat = along_sides(&[[0.0; 3], [2.8, 0.0, 0.0], [2.8, 0.1, 0.0], [0.3, 0.1, 0.0], [0.3, 5.0, 0.0], [0.0, 5.0, 0.0]], 60);
        checked(&flat.iter().map(on_cylinder).collect::<Vec<_>>(), &[]);
    }

    #[test]
    fn clear_views_of_folding_patches_are_found_in_time() {
        // An L on a cylinder: a thin strip 2.8 radians round and a tall column at one end, which draws the widest view away from
        // the clear ones. Those look at the outside of the whole patch, so they lie between 2.8 - π/2 and π/2.
        let flat = [[0.0, 0.0], [2.8, 0.0], [2.8, 0.1], [0.3, 0.1], [0.3, 5.0], [0.0, 5.0]].map(|[x, y]| [x, y, 0.0]);
        for per_side in [12, 15, 60, 80, 500] {
            let rim: Vec<P3> = along_sides(&flat, per_side).iter().map(|p| [p[0].cos(), p[0].sin(), p[1]]).collect();
            let started = std::time::Instant::now();
            assert!(facing(&rim, &[]).is_some(), "{} points", rim.len());
            let taken = started.elapsed().as_millis();
            let most = if rim.len() <= 500 { 20 } else { 100 } * if cfg!(debug_assertions) { 30 } else { super::super::BUSY };
            assert!(taken < most, "{} points: {taken} ms", rim.len());
            let normal = checked(&rim, &[])[2];
            let round = normal[1].atan2(normal[0]);
            // Straight sides between the points allow half a side more.
            let slack = 0.01 + 1.4 / per_side as f64;
            assert!(2.8 - FRAC_PI_2 - slack < round && round < FRAC_PI_2 + slack, "{} points: {round}", rim.len());
        }
    }

    #[test]
    fn a_view_is_found_where_the_widest_one_fails() {
        // The graph of a steep function over a ring-like C, seen without crossing from z; most of its area faces sideways.
        let lifted: Vec<P3> = along_sides(&c_shape(), 20).iter().map(|p| [p[0], p[1], 0.9 * p[0] * p[0]]).collect();
        assert!(matches!(look(&lifted, [0.0, 0.0, 1.0], 1e-12, &mut 1_000_000), View::Clear));
        checked(&lifted, &[]);
    }

    #[test]
    fn flat_outlines_bent_by_a_right_angle_unfold() {
        for fold in [0.5, 2.0, 3.9] {
            for angle in [0.3, 1.0, FRAC_PI_2] {
                let bend = |p: &P3| {
                    let beyond = (p[0] - fold).max(0.0);
                    [p[0].min(fold) + beyond * angle.cos(), p[1], beyond * angle.sin()]
                };
                checked(&along_sides(&c_shape(), 40).iter().map(bend).collect::<Vec<_>>(), &[]);
            }
        }
    }

    #[test]
    fn rims_that_cross_from_everywhere_are_refused_quickly() {
        let band = |count: usize| {
            let flat = along_sides(&[[0.0; 3], [1.5 * PI, 0.0, 0.0], [1.5 * PI, 1.0, 0.0], [0.0, 1.0, 0.0]], count / 4);
            flat.iter().map(|p| [p[0].cos(), p[0].sin(), p[1]]).collect::<Vec<P3>>()
        };
        // Every view of a knot has crossings.
        let knot = |count: usize| {
            ring(count, |a| [a.sin() + 2.0 * (2.0 * a).sin(), a.cos() - 2.0 * (2.0 * a).cos(), -(3.0 * a).sin()])
        };
        for count in [80, 240, 500, 3000] {
            for rim in [band(count), knot(count)] {
                // (The quickest of three: what else the machine does only adds time.)
                let taken = (0..3).map(|_| {
                    let started = std::time::Instant::now();
                    assert!(facing(&rim, &[]).is_none());
                    started.elapsed().as_millis()
                }).min().unwrap();
                // Without optimisation, thirty times as long is allowed.
                let most = if count <= 500 { 20 } else { 100 } * if cfg!(debug_assertions) { 30 } else { super::super::BUSY };
                assert!(taken < most, "{count} points: {taken} ms");
            }
        }
    }

    #[test]
    fn a_flat_rim_that_crosses_itself_is_refused() {
        // A figure of eight with one loop larger, so that it does have an area.
        let eight = along_sides(&[[0.0; 3], [3.0, 3.0, 0.0], [3.0, 0.0, 0.0], [0.0, 1.0, 0.0]], 10);
        assert!(length(vector_area(&eight)) > 0.1);
        assert!(facing(&eight, &[]).is_none());
    }

    #[test]
    fn three_thousand_points_are_quick() {
        let rim = ring(3000, |a| [3.0 * a.cos(), 2.0 * a.sin(), 0.5 * (2.0 * a).cos()]);
        let started = std::time::Instant::now();
        assert!(facing(&rim, &[[1.0, 0.0, 2.0]]).is_some());
        let taken = started.elapsed().as_millis();
        // Some room above "a few milliseconds" for a busy machine, and ten times that without optimisation.
        assert!(taken < if cfg!(debug_assertions) { 500 } else { 50 }, "{taken} ms");
    }

    #[test]
    fn rims_without_area_or_with_bad_numbers_are_refused() {
        let line: Vec<P3> = (0..40).map(|i| times([1.0, 2.0, 0.5], (i as f64 * 0.37).sin())).collect();
        assert!(facing(&line, &[]).is_none());
        let there: Vec<P3> = (0..30).map(|i| [i as f64, (i as f64).sin(), (i as f64 * 0.5).cos()]).collect();
        let and_back: Vec<P3> = there.iter().chain(there[1..29].iter().rev()).copied().collect();
        assert!(facing(&and_back, &[]).is_none());
        assert!(facing(&[], &[]).is_none());
        assert!(facing(&[[1.0; 3]; 5], &[]).is_none());
        let mut bad = rectangle();
        bad[3][1] = f64::NAN;
        assert!(facing(&bad, &[]).is_none());
        assert!(facing(&rectangle(), &[[f64::INFINITY, 0.0, 0.0]]).is_none());
    }

    #[test]
    fn the_box_fits_nearly_as_well_as_the_best_of_many() {
        for turned in 0..10 {
            let (s, c) = (turned as f64 * 0.3).sin_cos();
            let rim = ring(150, |a| {
                let (x, y) = (4.0 * a.cos() + 0.5 * (3.0 * a).sin(), a.sin());
                [c * x - s * y, s * x + c * y, 0.0]
            });
            let [across, up, _] = checked(&rim, &[]);
            let area = |x: P3, y: P3| {
                let width = |v: P3| {
                    let reach = |sign: f64| rim.iter().map(|p| sign * dot(*p, v)).fold(f64::MIN, f64::max);
                    reach(1.0) + reach(-1.0)
                };
                width(x) * width(y)
            };
            let best = (0..900).map(|k| (k as f64 * PI / 1800.0).sin_cos()).map(|(s, c)| area([c, s, 0.0], [-s, c, 0.0])).fold(f64::MAX, f64::min);
            assert!(area(across, up) <= best * 1.0001);
        }
    }
}
