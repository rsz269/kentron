use super::*;

// ---------------------------------------------------------------------------------------
// R1–R3
// ---------------------------------------------------------------------------------------

/// Sweep `k` is shape `k`; cells are shapes from 100 on; faces are plain numbers.
#[derive(Default)]
struct Pipe {
    /// Shapes and their faces.
    shapes: Vec<(usize, Vec<usize>)>,
    /// Faces and their areas (1 where not given).
    areas: Vec<(usize, f64)>,
    cells: Vec<(Vec<bool>, usize)>,
    /// (face, piece, corner)
    past: Vec<(usize, usize, usize)>,
    asked: Vec<Vec<usize>>,
    fail: bool,
}

impl CornerOps for Pipe {
    type S = usize;
    fn sweep(&self, k: usize) -> usize {
        k
    }
    fn cells(&mut self, shapes: &[usize]) -> Result<Vec<(Vec<bool>, usize)>, String> {
        self.asked.push(shapes.to_vec());
        if self.fail {
            return Err("no cells".to_string());
        }
        Ok(self.cells.clone())
    }
    fn faces(&self, s: usize) -> Vec<usize> {
        self.shapes.iter().find(|(shape, _)| *shape == s).map_or(Vec::new(), |(_, faces)| faces.clone())
    }
    fn area(&self, face: usize) -> f64 {
        self.areas.iter().find(|(f, _)| *f == face).map_or(1.0, |(_, area)| *area)
    }
    fn past(&self, face: usize, k: usize, corner: usize) -> bool {
        self.past.contains(&(face, k, corner))
    }
    fn knee(&mut self, k: usize, trimmed: bool) -> Result<Vec<usize>, String> {
        if self.fail {
            return Err("no knee".to_string());
        }
        Ok(vec![k, usize::from(trimmed)])
    }
}

/// Pieces 2 and 0 of three, crossing at corner 2. Whole faces: 10 (area 5) of piece 2, 20
/// (area 7) of piece 0. Faces 30 and 40 run past the corner.
fn crossing(area_30: f64, area_40: f64) -> Pipe {
    Pipe {
        shapes: vec![(2, vec![10]), (0, vec![20]), (100, vec![30, 31]), (101, vec![40, 41]), (102, vec![50])],
        areas: vec![(10, 5.0), (20, 7.0), (30, area_30), (31, 5.0), (40, area_40), (41, 7.0), (50, 5.0)],
        cells: vec![(vec![true, false], 100), (vec![false, true], 101), (vec![true, true], 102)],
        past: vec![(30, 2, 2), (40, 0, 2), (50, 2, 2), (50, 0, 2)],
        ..Pipe::default()
    }
}

#[test]
fn trimming_holds_where_the_dropped_faces_were_cut() {
    // 31 and 41 are whole but stay; 50 is whole but in both sweeps. 30 has the area of a
    // face of the other piece only.
    let mut pipe = crossing(7.0, 3.0);
    assert_eq!(trimming_fails(&mut pipe, 2, 3), Ok(false));
    assert_eq!(pipe.asked, vec![vec![2, 0]]);
}

#[test]
fn trimming_fails_where_a_dropped_face_is_whole() {
    assert_eq!(trimming_fails(&mut crossing(5.0, 3.0), 2, 3), Ok(true));
    assert_eq!(trimming_fails(&mut crossing(2.0, 7.0), 2, 3), Ok(true));
    // Indices are modulo n.
    assert_eq!(trimming_fails(&mut crossing(2.0, 7.0), 5, 3), Ok(true));
}

#[test]
fn whole_areas_are_compared_relatively() {
    assert_eq!(trimming_fails(&mut crossing(5.0 * (1.0 + 5e-8), 3.0), 2, 3), Ok(true));
    assert_eq!(trimming_fails(&mut crossing(5.0 * (1.0 + 2e-7), 3.0), 2, 3), Ok(false));
}

/// Piece 1 with cells inside it only, in it and another, and outside it.
fn middle() -> Pipe {
    Pipe {
        shapes: vec![(100, vec![1, 2, 3]), (101, vec![4]), (102, vec![5]), (103, vec![6]), (104, vec![7])],
        cells: vec![
            (vec![true, false, false], 100),
            (vec![true, true, false], 101),
            (vec![true, false, true], 102),
            (vec![false, true, false], 103),
            (vec![true, false, false], 104),
        ],
        past: vec![(2, 1, 0), (3, 1, 1)],
        ..Pipe::default()
    }
}

#[test]
fn piece_trimmed_both_ways_keeps_its_own_faces() {
    let mut pipe = middle();
    assert_eq!(trimmed_faces(&mut pipe, 1, 3, true, true), Ok(vec![1, 7]));
    assert_eq!(pipe.asked, vec![vec![1, 0, 2]]);
}

#[test]
fn faces_past_an_untrimmed_corner_stay() {
    for (before, after, shapes, kept) in [
        (true, false, vec![1, 0], vec![1, 3]),
        (false, true, vec![1, 2], vec![1, 2]),
    ] {
        let mut pipe = middle();
        pipe.cells = vec![(vec![true, false], 100), (vec![true, true], 101)];
        assert_eq!(trimmed_faces(&mut pipe, 1, 3, before, after), Ok(kept));
        assert_eq!(pipe.asked, vec![shapes]);
    }
    let mut pipe = middle();
    pipe.cells = vec![(vec![true], 100)];
    assert_eq!(trimmed_faces(&mut pipe, 1, 3, false, false), Ok(vec![1, 2, 3]));
    assert_eq!(pipe.asked, vec![vec![1]]);
}

#[test]
fn first_piece_of_a_closed_spine_follows_the_last() {
    let mut pipe = middle();
    pipe.cells = vec![(vec![true, false], 100)];
    pipe.past = vec![(1, 0, 3)];
    assert_eq!(trimmed_faces(&mut pipe, 0, 4, true, false), Ok(vec![2, 3]));
    assert_eq!(pipe.asked, vec![vec![0, 3]]);
}

#[test]
fn two_pieces_closing_on_each_other_split_once() {
    let mut pipe = middle();
    pipe.cells = vec![(vec![true, false], 100), (vec![true, true], 101)];
    pipe.past = vec![(1, 0, 1), (2, 0, 0)];
    assert_eq!(trimmed_faces(&mut pipe, 0, 2, true, true), Ok(vec![3]));
    assert_eq!(pipe.asked, vec![vec![0, 1]]);
}

#[test]
fn knee_is_asked_for_as_trimmed_or_not() {
    let mut pipe = Pipe::default();
    assert_eq!(knee(&mut pipe, 4, true), Ok(vec![4, 1]));
    assert_eq!(knee(&mut pipe, 4, false), Ok(vec![4, 0]));
}

#[test]
fn corner_errors_are_passed_on() {
    let mut pipe = Pipe { fail: true, ..Pipe::default() };
    assert_eq!(trimming_fails(&mut pipe, 0, 2), Err("no cells".to_string()));
    assert_eq!(trimmed_faces(&mut pipe, 0, 2, true, false), Err("no cells".to_string()));
    assert_eq!(knee(&mut pipe, 0, true), Err("no knee".to_string()));
}

#[test]
fn impossible_corners_are_errors() {
    let mut pipe = middle();
    assert!(trimming_fails(&mut pipe, 0, 0).is_err());
    assert!(trimming_fails(&mut pipe, 0, 1).is_err());
    assert!(trimmed_faces(&mut pipe, 0, 1, true, false).is_err());
    assert!(trimmed_faces(&mut pipe, 3, 3, false, false).is_err());
    // Cells that do not tell of every shape.
    pipe.cells = vec![(vec![true], 100)];
    assert!(trimmed_faces(&mut pipe, 1, 3, true, true).is_err());
}
