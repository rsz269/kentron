use super::shell_closes;

#[test]
fn shells() {
    // A tetrahedron: four faces of three edges, each edge used twice.
    let faces = [[0, 1, 2], [0, 3, 4], [1, 4, 5], [2, 5, 3]];
    let all: Vec<(u64, bool)> = faces.iter().flatten().map(|&e| (e, false)).collect();
    assert!(shell_closes(&all));
    assert!(!shell_closes(&all[..9]));
    // A cone: its side uses its seam twice and has a degenerate edge at the tip.
    assert!(shell_closes(&[(1, false), (2, false), (2, false), (3, true), (1, false)]));
    // Three uses of an edge will do; none at all, or only degenerate ones, will not.
    assert!(shell_closes(&[(7, false), (7, false), (7, false)]));
    assert!(!shell_closes(&[]));
    assert!(!shell_closes(&[(3, true), (3, true)]));
    assert!(!shell_closes(&[(3, true), (3, false)]));
}
