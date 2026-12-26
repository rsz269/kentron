//! A kernel that can do just what each test says, and that checks what `Corners` asks of its callers.

use crate::pieces::set44::{close_corners, Corners, End, Way};

/// Ends are named by their round; `can` lists the calls that work.
#[derive(Default)]
struct Kernel {
    can: Vec<(Way, Vec<usize>)>,
    all: Vec<End>,
    calls: Vec<(Way, Vec<usize>)>,
    settled: Vec<End>,
}

impl Kernel {
    fn new(all: &[End], can: &[(Way, &[usize])]) -> Self {
        Kernel { can: can.iter().map(|(way, rounds)| (*way, rounds.to_vec())).collect(), all: all.to_vec(), ..Default::default() }
    }

    fn works(&mut self, way: Way, ends: &[End]) -> bool {
        assert!(ends.iter().all(|end| end.vertex == ends[0].vertex));
        assert!(ends.iter().all(|end| !self.settled.contains(end)), "an end offered again after it was settled");
        let call = (way, ends.iter().map(|end| end.round).collect::<Vec<_>>());
        let works = self.can.contains(&call);
        self.calls.push(call);
        if works {
            self.settled.extend(ends);
        }
        works
    }

    fn or_error(&mut self, way: Way, ends: &[End]) -> Result<(), String> {
        if self.works(way, ends) { Ok(()) } else { Err(format!("no {way:?}")) }
    }
}

impl Corners for Kernel {
    type Error = String;
    fn corner(&mut self, ends: &[End]) -> Result<(), String> {
        assert!(ends.len() >= 3);
        self.or_error(Way::Corner, ends)
    }
    fn mitre(&mut self, a: End, b: End) -> Result<(), String> {
        self.or_error(Way::Mitre, &[a, b])
    }
    fn patch(&mut self, a: End, b: End) -> Result<(), String> {
        self.or_error(Way::Patch, &[a, b])
    }
    fn join_smoothly(&mut self, a: End, b: End) -> Result<bool, String> {
        Ok(self.works(Way::JoinSmoothly, &[a, b]))
    }
    fn close_on_face(&mut self, end: End) -> Result<(), String> {
        assert!(self.all.iter().all(|other| other.vertex != end.vertex || other.round == end.round));
        self.or_error(Way::CloseOnFace, &[end])
    }
    fn close_at_rim(&mut self, end: End) -> Result<bool, String> {
        Ok(self.works(Way::CloseAtRim, &[end]))
    }
    fn close_point(&mut self, end: End) -> Result<(), String> {
        assert!(end.vanishes);
        self.or_error(Way::ClosePoint, &[end])
    }
}

fn end(round: usize, vertex: usize) -> End {
    End { round, side: 0, vertex, vanishes: false }
}

fn ends(count: usize) -> Vec<End> {
    (0..count).map(|round| end(round, 5)).collect()
}

/// The calls that settled something, after checking that they settled every end.
fn settling(all: &[End], can: &[(Way, &[usize])]) -> Vec<(Way, Vec<usize>)> {
    let mut kernel = Kernel::new(all, can);
    close_corners(&mut kernel, all).unwrap();
    assert_eq!(kernel.settled.len(), all.len());
    let Kernel { can, calls, .. } = kernel;
    calls.into_iter().filter(|call| can.contains(call)).collect()
}

#[test]
fn a_single_end_takes_whichever_way_works() {
    let plain = [end(0, 5)];
    assert_eq!(settling(&plain, &[(Way::CloseAtRim, &[0])]), [(Way::CloseAtRim, vec![0])]);
    assert_eq!(settling(&plain, &[(Way::CloseOnFace, &[0])]), [(Way::CloseOnFace, vec![0])]);
    let narrowed = [End { vanishes: true, ..plain[0] }];
    assert_eq!(settling(&narrowed, &[(Way::ClosePoint, &[0]), (Way::CloseOnFace, &[0])]), [(Way::ClosePoint, vec![0])]);
    assert_eq!(settling(&narrowed, &[(Way::CloseOnFace, &[0])]), [(Way::CloseOnFace, vec![0])]);
}

/// Over every set of abilities at a vertex of two rounds: it is closed exactly if some set of calls closes it.
#[test]
fn two_ends_are_closed_whenever_they_can_be() {
    let abilities: [(Way, &[usize]); 5] =
        [(Way::JoinSmoothly, &[0, 1]), (Way::Mitre, &[0, 1]), (Way::Patch, &[0, 1]), (Way::CloseAtRim, &[0]), (Way::CloseAtRim, &[1])];
    for set in 0..32usize {
        let can: Vec<_> = (0..5).filter(|bit| set >> bit & 1 == 1).map(|bit| abilities[bit]).collect();
        let mut kernel = Kernel::new(&ends(2), &can);
        let result = close_corners(&mut kernel, &ends(2));
        assert_eq!(result.is_ok(), set & 0b111 != 0 || set >> 3 == 0b11, "abilities {set:b}");
        match result {
            Ok(()) => assert_eq!(kernel.settled.len(), 2),
            Err(failure) => assert_eq!(failure.open.len() + kernel.settled.len(), 2),
        }
        // The inexact way only where the exact ones for the pair fail.
        if set & 0b011 != 0 {
            assert!(kernel.calls.iter().all(|(way, _)| *way != Way::Patch));
        }
    }
}

#[test]
fn many_ends_take_one_corner_or_smaller_groups() {
    use Way::*;
    assert_eq!(settling(&ends(3), &[(Corner, &[0, 1, 2]), (Mitre, &[0, 1])]), [(Corner, vec![0, 1, 2])]);
    assert_eq!(settling(&ends(3), &[(Mitre, &[0, 2]), (CloseAtRim, &[1])]), [(Mitre, vec![0, 2]), (CloseAtRim, vec![1])]);
    let crossing: [(Way, &[usize]); 3] = [(JoinSmoothly, &[0, 2]), (JoinSmoothly, &[1, 3]), (Corner, &[0, 1, 2])];
    assert_eq!(settling(&ends(4), &crossing), [(JoinSmoothly, vec![0, 2]), (JoinSmoothly, vec![1, 3])]);
    assert_eq!(settling(&ends(4), &[(Corner, &[0, 1, 3]), (CloseAtRim, &[2])]), [(Corner, vec![0, 1, 3]), (CloseAtRim, vec![2])]);
    assert_eq!(settling(&ends(5), &[(Corner, &[0, 2, 4]), (Patch, &[1, 3])]), [(Corner, vec![0, 2, 4]), (Patch, vec![1, 3])]);
}

/// Where nothing works, the calls are counted by hand: one end can only ask for a rim; three ways for each pair; corners of
/// every group of three or more up to five ends, and beyond that of all ends and of all but one.
#[test]
fn a_hopeless_vertex_takes_few_calls() {
    for count in [2, 3, 4, 5, 6, 8, 16, 20, 40] {
        let mut kernel = Kernel::new(&ends(count), &[]);
        let failure = close_corners(&mut kernel, &ends(count)).unwrap_err();
        let pairs = count * (count - 1) / 2;
        let corners = if count <= 5 { (1usize << count) - 1 - count - pairs } else { 1 + count };
        assert_eq!(kernel.calls.len(), corners + 3 * pairs + count, "{count} ends");
        assert_eq!((failure.attempts.len(), failure.open.len()), (kernel.calls.len(), count));
    }
}

/// Each end settled alone opens new groups to try, so this is the longest way through a vertex.
#[test]
fn many_ends_settled_one_by_one_take_few_calls() {
    for count in [6, 16, 20] {
        let rounds: Vec<usize> = (0..count).collect();
        let rims: Vec<(Way, &[usize])> = rounds.chunks(1).map(|round| (Way::CloseAtRim, round)).collect();
        for able in [count - 1, count] {
            let mut kernel = Kernel::new(&ends(count), &rims[..able]);
            let result = close_corners(&mut kernel, &ends(count));
            assert_eq!((result.is_ok(), kernel.settled.len()), (able == count, able));
            assert!(kernel.calls.len() <= 2 * count * count + 3 * count, "{} calls for {count} ends", kernel.calls.len());
        }
    }
}

#[test]
fn many_ends_still_take_the_groups_that_are_tried() {
    use Way::*;
    let all_but_one: [(Way, &[usize]); 2] = [(Corner, &[0, 1, 2, 4, 5, 6, 7]), (CloseAtRim, &[3])];
    assert_eq!(settling(&ends(8), &all_but_one).len(), 2);
    let pairs: [(Way, &[usize]); 4] = [(JoinSmoothly, &[0, 4]), (JoinSmoothly, &[1, 5]), (Mitre, &[2, 6]), (Patch, &[3, 7])];
    assert_eq!(settling(&ends(8), &pairs).len(), 4);
    // Once a pair is settled, few enough are left for every group.
    let pair_and_corner: [(Way, &[usize]); 3] = [(Mitre, &[0, 1]), (Corner, &[2, 3, 5]), (CloseAtRim, &[4])];
    assert_eq!(settling(&ends(6), &pair_and_corner).len(), 3);
}

#[test]
fn a_narrowed_round_leaves_the_others_to_each_other() {
    let mut all = ends(3);
    all[1].vanishes = true;
    let can: [(Way, &[usize]); 2] = [(Way::ClosePoint, &[1]), (Way::Mitre, &[0, 2])];
    assert_eq!(settling(&all, &can), [(Way::ClosePoint, vec![1]), (Way::Mitre, vec![0, 2])]);
}

#[test]
fn a_round_along_a_closed_edge_meets_itself() {
    let all = [end(0, 5), End { side: 1, ..end(0, 5) }];
    assert_eq!(settling(&all, &[(Way::JoinSmoothly, &[0, 0])]), [(Way::JoinSmoothly, vec![0, 0])]);
    assert_eq!(settling(&all, &[(Way::CloseOnFace, &[0])]).len(), 2);
}

#[test]
fn a_failure_names_the_vertex_and_the_first_error() {
    let all = [end(0, 9), end(1, 9), end(2, 9), end(3, 2), end(4, 12)];
    let mut kernel = Kernel::new(&all, &[(Way::CloseOnFace, &[3]), (Way::CloseOnFace, &[4]), (Way::Mitre, &[0, 1])]);
    let failure = close_corners(&mut kernel, &all).unwrap_err();
    assert_eq!((failure.vertex, &failure.open), (9, &vec![all[2]]));
    let cause = failure.cause().unwrap();
    assert_eq!((cause.way, cause.ends.len(), cause.error.as_deref()), (Way::Corner, 3, Some("no Corner")));
    let text = failure.to_string();
    assert!(text.contains("vertex 9") && text.contains("round 2 at its start") && text.contains("no Corner"), "{text}");
    // No call was made twice, and none at the vertex after the failed one.
    assert!(kernel.calls.iter().enumerate().all(|(i, call)| !kernel.calls[..i].contains(call)));
    assert!(kernel.calls.iter().all(|(_, rounds)| !rounds.contains(&4)));
}

#[test]
fn the_same_input_gives_the_same_calls() {
    let all: Vec<End> = (0..12).map(|round| end(round, 100 - round / 3)).collect();
    let can: [(Way, &[usize]); 4] = [(Way::Corner, &[9, 10, 11]), (Way::Corner, &[6, 7, 8]), (Way::Mitre, &[3, 5]), (Way::CloseAtRim, &[4])];
    let calls = || {
        let mut kernel = Kernel::new(&all, &can);
        let failure = close_corners(&mut kernel, &all).unwrap_err();
        assert_eq!(failure.vertex, 100);
        kernel.calls
    };
    assert_eq!(calls(), calls());
}

#[test]
fn repeated_and_contradictory_ends() {
    let one = end(0, 5);
    let mut kernel = Kernel::new(&[one], &[(Way::CloseOnFace, &[0])]);
    close_corners(&mut kernel, &[one, one]).unwrap();
    assert_eq!(kernel.settled, [one]);

    let mut kernel = Kernel::new(&[one], &[(Way::CloseOnFace, &[0])]);
    let failure = close_corners(&mut kernel, &[one, end(0, 6)]).unwrap_err();
    assert!(failure.attempts.is_empty() && kernel.calls.is_empty());
    assert_eq!(failure.open, [one, end(0, 6)]);

    assert!(close_corners(&mut kernel, &[]).is_ok());
}
