//! The order and direction in which the edges of a loft section are run through.

use super::P3;

/// How finely ends are gathered into places, as parts of the tolerance. The finer ones are for sections with
/// edges or gaps near the size of the tolerance, where whole stretches would fall into one place.
const GATHERING: [f64; 3] = [1.0, 0.1, 0.001];

/// An edge and whether it is run through from its end to its start.
type Step = (usize, bool);

/// One path, end to start, through all edges of a section, given by their start and end points: each edge's index and
/// whether it is turned round. `None` if there is no such path, or if a number is not finite or the tolerance negative.
///
/// Edge 0 is never turned, and a closed path starts with it. Edges listed in path order keep that order; where there is
/// a choice, the path keeps to the listed order and directions as far as it can. No joint is wider than `tolerance`.
///
/// Only if edges or gaps are about as small as the tolerance can a path be missed: the search for it is limited.
pub fn section_path(ends: &[(P3, P3)], tolerance: f64) -> Option<Vec<(usize, bool)>> {
    let finite = ends.iter().all(|(start, end)| start.iter().chain(end).all(|number| number.is_finite()));
    if !finite || tolerance.is_nan() || tolerance < 0.0 {
        return None;
    }
    if ends.is_empty() {
        return Some(Vec::new());
    }
    let mut path = GATHERING.iter().find_map(|part| Section::new(ends, tolerance, tolerance * part).path())?;

    let first_point = directed(ends, path[0]).0;
    let last_point = directed(ends, path[path.len() - 1]).1;
    if distance(first_point, last_point) <= tolerance {
        let first_edge = path.iter().position(|step| step.0 == 0)?;
        path.rotate_left(first_edge);
    }
    Some(path)
}

/// The edges of a section as links between places, a place being a group of ends that lie together.
struct Section<'a> {
    ends: &'a [(P3, P3)],
    tolerance: f64,
    /// For each edge the places of its start and its end.
    places: Vec<[usize; 2]>,
    /// For each place the edges that start or end there, each once.
    edges_at: Vec<Vec<usize>>,
}

/// The ways to go on from a point of the path, best first.
struct Fork {
    options: std::vec::IntoIter<Step>,
    /// Only one edge is left here, so there is nothing to weigh up.
    forced: bool,
}

impl<'a> Section<'a> {
    fn new(ends: &'a [(P3, P3)], tolerance: f64, gathering: f64) -> Self {
        let places = places_of_ends(ends, gathering);
        let mut edges_at = vec![Vec::new(); 2 * ends.len()];
        for (edge, &[start, end]) in places.iter().enumerate() {
            edges_at[start].push(edge);
            if end != start {
                edges_at[end].push(edge);
            }
        }
        Section { ends, tolerance, places, edges_at }
    }

    fn path(&self) -> Option<Vec<Step>> {
        let count = self.ends.len();
        let mut tries_left = 10 * count + 1000;
        let mut used = vec![false; count];
        let mut path: Vec<Step> = Vec::with_capacity(count);
        let mut forks = vec![Fork { options: self.beginnings()?.into_iter(), forced: false }];
        while let Some(fork) = forks.last_mut() {
            let forced = fork.forced;
            let Some(step) = fork.options.next() else {
                forks.pop();
                if let Some((edge, _)) = path.pop() {
                    used[edge] = false;
                }
                continue;
            };
            if tries_left == 0 {
                return None;
            }
            tries_left -= 1;
            if !forced && !self.can_finish_after(step, &used) {
                continue;
            }
            used[step.0] = true;
            path.push(step);
            if path.len() == count {
                return Some(path);
            }
            forks.push(self.fork_after(step, &used));
        }
        None
    }

    /// The possible first steps, best first; `None` if too many places have an odd number of ends.
    fn beginnings(&self) -> Option<Vec<Step>> {
        let mut ends_at = vec![0_usize; self.edges_at.len()];
        for place in self.places.iter().flatten() {
            ends_at[*place] += 1;
        }
        let odd_places: Vec<usize> = (0..ends_at.len()).filter(|&place| ends_at[place] % 2 == 1).collect();
        if odd_places.is_empty() {
            return Some(vec![(0, false)]);
        }
        if odd_places.len() > 2 {
            return None;
        }
        let mut steps: Vec<Step> = odd_places.iter().flat_map(|&place| self.steps_from(place)).collect();
        steps.sort_by_key(|&(edge, turned)| (turned, edge));
        Some(steps)
    }

    fn fork_after(&self, last: Step, used: &[bool]) -> Fork {
        let count = self.ends.len();
        let place = self.place_after(last);
        let point = directed(self.ends, last).1;
        let mut options: Vec<Step> = self
            .steps_from(place)
            .into_iter()
            .filter(|&step| !used[step.0] && distance(point, directed(self.ends, step).0) <= self.tolerance)
            .collect();
        options.sort_by_key(|&(edge, turned)| {
            let is_next_listed = edge == (last.0 + 1) % count;
            (!is_next_listed, turned, (edge + count - last.0) % count)
        });
        let forced = self.edges_at[place].iter().filter(|&&edge| !used[edge]).count() == 1;
        Fork { options: options.into_iter(), forced }
    }

    /// All steps that begin at a place. Edge 0 may not be turned.
    fn steps_from(&self, place: usize) -> Vec<Step> {
        let both_ways = self.edges_at[place].iter().flat_map(|&edge| [(edge, false), (edge, true)]);
        let begins_here = |&(edge, turned): &Step| self.places[edge][usize::from(turned)] == place && (edge, turned) != (0, true);
        both_ways.filter(begins_here).collect()
    }

    fn place_after(&self, (edge, turned): Step) -> usize {
        self.places[edge][usize::from(!turned)]
    }

    /// Whether all other unused edges can still be reached after this step, edge 0 from its start.
    fn can_finish_after(&self, step: Step, used: &[bool]) -> bool {
        let mut reached = used.to_vec();
        reached[step.0] = true;
        let first_is_ahead = !reached[0];
        reached[0] = true;
        let mut visited = vec![false; self.edges_at.len()];
        self.spread(self.place_after(step), &mut visited, &mut reached);
        if first_is_ahead {
            let [start, end] = self.places[0];
            if !visited[start] {
                return false;
            }
            self.spread(end, &mut visited, &mut reached);
        }
        reached.iter().all(|&is_reached| is_reached)
    }

    /// Marks every place and edge that can be reached from `place` over edges not marked yet.
    fn spread(&self, place: usize, visited: &mut [bool], reached: &mut [bool]) {
        let mut waiting = vec![place];
        while let Some(place) = waiting.pop() {
            if visited[place] {
                continue;
            }
            visited[place] = true;
            for &edge in &self.edges_at[place] {
                if !reached[edge] {
                    reached[edge] = true;
                    waiting.extend(self.places[edge]);
                }
            }
        }
    }
}

/// The points where a step begins and ends.
fn directed(ends: &[(P3, P3)], (edge, turned): Step) -> (P3, P3) {
    let (start, end) = ends[edge];
    if turned {
        (end, start)
    } else {
        (start, end)
    }
}

fn distance(a: P3, b: P3) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]).hypot(a[2] - b[2])
}

/// For each edge the places of its start and end: ends linked by gaps within `gathering` share a place.
/// Places are numbered below twice the number of edges, not all numbers being used.
fn places_of_ends(ends: &[(P3, P3)], gathering: f64) -> Vec<[usize; 2]> {
    let points: Vec<P3> = ends.iter().flat_map(|&(start, end)| [start, end]).collect();
    let extent = |axis: usize| {
        let numbers = points.iter().map(|point| point[axis]);
        numbers.clone().fold(f64::NEG_INFINITY, f64::max) - numbers.fold(f64::INFINITY, f64::min)
    };
    let widest = (0..3).max_by(|&a, &b| extent(a).total_cmp(&extent(b))).unwrap_or(0);
    let mut along: Vec<usize> = (0..points.len()).collect();
    along.sort_by(|&a, &b| points[a][widest].total_cmp(&points[b][widest]));

    let mut leaders: Vec<usize> = (0..points.len()).collect();
    for (rank, &point) in along.iter().enumerate() {
        for &other in &along[rank + 1..] {
            if points[other][widest] - points[point][widest] > gathering {
                break;
            }
            let (leader, other_leader) = (leader_of(&mut leaders, point), leader_of(&mut leaders, other));
            if leader != other_leader && distance(points[point], points[other]) <= gathering {
                leaders[other_leader] = leader;
            }
        }
    }
    (0..ends.len()).map(|edge| [leader_of(&mut leaders, 2 * edge), leader_of(&mut leaders, 2 * edge + 1)]).collect()
}

/// The point that stands for the whole group of `point`; shortens the way there for later calls.
fn leader_of(leaders: &mut [usize], mut point: usize) -> usize {
    while leaders[point] != point {
        leaders[point] = leaders[leaders[point]];
        point = leaders[point];
    }
    point
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{Duration, Instant};

    const TOLERANCE: f64 = 1e-6;

    fn at(place: usize) -> P3 {
        let place = place as f64;
        [place, place * place, -place]
    }

    /// Edges between numbered places that lie far apart.
    fn edges(links: &[(usize, usize)]) -> Vec<(P3, P3)> {
        links.iter().map(|&(start, end)| (at(start), at(end))).collect()
    }

    fn path_of(links: &[(usize, usize)]) -> Option<Vec<Step>> {
        section_path(&edges(links), TOLERANCE)
    }

    fn as_listed(count: usize) -> Vec<Step> {
        (0..count).map(|edge| (edge, false)).collect()
    }

    /// Checks everything promised of every path.
    fn assert_good_path(ends: &[(P3, P3)], tolerance: f64, path: &[Step]) {
        let mut indices: Vec<usize> = path.iter().map(|step| step.0).collect();
        indices.sort_unstable();
        assert!(indices.into_iter().eq(0..ends.len()), "every edge once: {path:?}");
        assert!(path.contains(&(0, false)), "first edge not turned: {path:?}");
        for pair in path.windows(2) {
            let gap = distance(directed(ends, pair[0]).1, directed(ends, pair[1]).0);
            assert!(gap <= tolerance, "gap {gap} in {path:?}");
        }
        let closing_gap = distance(directed(ends, path[path.len() - 1]).1, directed(ends, path[0]).0);
        assert!(closing_gap > tolerance || path[0] == (0, false), "closed path starts with the first edge: {path:?}");
    }

    /// Whether the edges in this order, turned as needed but the first edge not, make a path.
    fn is_path_order(links: &[(usize, usize)], order: &[usize]) -> bool {
        (0..1_u32 << order.len()).any(|turns| {
            let run = |edge: usize| {
                let (start, end) = links[edge];
                if turns >> edge & 1 == 1 { (end, start) } else { (start, end) }
            };
            turns & 1 == 0 && order.windows(2).all(|pair| run(pair[0]).1 == run(pair[1]).0)
        })
    }

    fn all_orders(count: usize) -> Vec<Vec<usize>> {
        if count == 0 {
            return vec![Vec::new()];
        }
        let mut orders = Vec::new();
        for shorter in all_orders(count - 1) {
            for position in 0..count {
                let mut order = shorter.clone();
                order.insert(position, count - 1);
                orders.push(order);
            }
        }
        orders
    }

    #[test]
    fn agrees_with_brute_force_on_all_small_sections() {
        const PLACES: usize = 3;
        for count in 1..=4 {
            let orders = all_orders(count);
            for code in 0..(PLACES * PLACES).pow(count as u32) {
                let mut rest = code;
                let mut links = Vec::new();
                for _ in 0..count {
                    links.push((rest % PLACES, rest / PLACES % PLACES));
                    rest /= PLACES * PLACES;
                }
                let found = path_of(&links);
                let exists = orders.iter().any(|order| is_path_order(&links, order));
                assert_eq!(found.is_some(), exists, "{links:?}");
                if let Some(path) = found {
                    assert_good_path(&edges(&links), TOLERANCE, &path);
                    let listed: Vec<usize> = (0..count).collect();
                    if is_path_order(&links, &listed) {
                        assert!(path.iter().map(|step| step.0).eq(listed), "{links:?} gave {path:?}");
                    }
                    if links.windows(2).all(|pair| pair[0].1 == pair[1].0) {
                        assert_eq!(path, as_listed(count), "{links:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn no_edges_and_one_edge() {
        assert_eq!(section_path(&[], TOLERANCE), Some(vec![]));
        assert_eq!(path_of(&[(1, 2)]), Some(vec![(0, false)]));
        assert_eq!(path_of(&[(1, 1)]), Some(vec![(0, false)]));
    }

    #[test]
    fn the_first_edge_sets_the_direction_even_inside_an_open_path() {
        assert_eq!(path_of(&[(1, 2), (2, 3), (0, 1)]), Some(vec![(2, false), (0, false), (1, false)]));
        assert_eq!(path_of(&[(1, 0), (1, 2)]), Some(vec![(1, true), (0, false)]));
    }

    #[test]
    fn a_closed_section_starts_with_the_first_edge() {
        assert_eq!(path_of(&[(2, 3), (1, 0), (1, 2), (0, 3)]), Some(vec![(0, false), (3, true), (1, true), (2, false)]));
    }

    #[test]
    fn a_figure_of_eight_keeps_listed_order_and_directions() {
        assert_eq!(path_of(&[(0, 1), (1, 0), (0, 2), (2, 0)]), Some(as_listed(4)));
        let shuffled = path_of(&[(0, 1), (2, 0), (1, 0), (0, 2)]);
        assert_eq!(shuffled, Some(vec![(0, false), (2, false), (3, false), (1, false)]));
    }

    #[test]
    fn a_loop_is_run_before_the_way_out() {
        assert_eq!(path_of(&[(0, 1), (1, 2), (1, 3), (3, 1)]), Some(vec![(0, false), (2, false), (3, false), (1, false)]));
        assert_eq!(path_of(&[(0, 1), (1, 2), (2, 3), (1, 1)]), Some(vec![(0, false), (3, false), (1, false), (2, false)]));
    }

    #[test]
    fn no_path_through_branches_or_separate_parts() {
        assert_eq!(path_of(&[(0, 1), (0, 2), (0, 3)]), None);
        assert_eq!(path_of(&[(0, 1), (2, 3)]), None);
        assert_eq!(path_of(&[(0, 1), (1, 0), (2, 3), (3, 2)]), None);
    }

    #[test]
    fn gaps_count_up_to_the_tolerance() {
        let with_gap = |gap: f64| [([0.0; 3], [5.0, 0.0, 0.0]), ([5.0, gap, 0.0], [9.0, 0.0, 0.0])];
        assert_eq!(section_path(&with_gap(0.9), 1.0), Some(as_listed(2)));
        assert_eq!(section_path(&with_gap(1.0), 1.0), Some(as_listed(2)));
        assert_eq!(section_path(&with_gap(1.1), 1.0), None);
        assert_eq!(section_path(&with_gap(0.0), 0.0), Some(as_listed(2)));
    }

    #[test]
    fn an_edge_shorter_than_the_tolerance_is_turned_where_only_that_closes_the_gaps() {
        let on_line = |start: f64, end: f64| ([start, 0.0, 0.0], [end, 0.0, 0.0]);
        let ends = [on_line(-5.0, 0.0), on_line(0.9, 0.0), on_line(1.5, 9.0)];
        assert_eq!(section_path(&ends, 1.0), Some(vec![(0, false), (1, true), (2, false)]));
    }

    #[test]
    fn a_line_of_edges_shorter_than_the_tolerance() {
        let piece = |k: usize| ([0.6 * k as f64, 0.0, 0.0], [0.6 * (k + 1) as f64, 0.0, 0.0]);
        let listed: Vec<_> = (0..40).map(piece).collect();
        assert_eq!(section_path(&listed, 1.0), Some(as_listed(40)));
        let shuffled: Vec<_> = (0..40).map(|k| piece((k * 7 + 11) % 40)).collect();
        let path = section_path(&shuffled, 1.0).expect("the line itself is a path");
        assert_good_path(&shuffled, 1.0, &path);
    }

    #[test]
    fn bad_numbers_give_none() {
        for bad in [f64::NAN, f64::INFINITY] {
            assert_eq!(section_path(&[([0.0; 3], [bad, 0.0, 0.0])], TOLERANCE), None);
        }
        for bad in [f64::NAN, -1.0] {
            assert_eq!(section_path(&edges(&[(0, 1)]), bad), None);
        }
    }

    /// The bound is loose, for unoptimized builds on busy machines; it is there to catch runaway growth.
    #[test]
    fn a_thousand_edges_are_quick_and_repeatable() {
        let shuffled = |k: usize| k * 387 % 1000;
        let ring = |k: usize| if k % 3 == 0 { ((k + 1) % 1000, k) } else { (k, (k + 1) % 1000) };
        let petals = |k: usize| if k % 2 == 0 { (0, k / 2 + 1) } else { (k / 2 + 1, 0) };
        let sections: [Vec<(usize, usize)>; 4] = [
            (0..1000).map(|k| ring(shuffled(k))).collect(),
            (0..999).map(|k| (k, k + 1)).collect(),
            (0..1000).map(|k| petals(shuffled(k))).collect(),
            vec![(0, 0); 1000],
        ];
        for links in &sections {
            let ends = edges(links);
            let begun = Instant::now();
            let path = section_path(&ends, TOLERANCE).expect("there is a path");
            let taken = begun.elapsed();
            assert_good_path(&ends, TOLERANCE, &path);
            assert_eq!(section_path(&ends, TOLERANCE), Some(path));
            assert!(taken < Duration::from_secs(2), "{taken:?}");
        }
    }
}
