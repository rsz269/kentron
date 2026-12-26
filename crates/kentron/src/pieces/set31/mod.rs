//! Trimming a pipe's pieces where they cross inside a corner, written in a clean room from behavioural requirements (2026-12-22).

#[cfg(test)]
mod tests;

// ---------------------------------------------------------------------------------------
// R. A pipe's pieces at a corner
// ---------------------------------------------------------------------------------------

/// Cells of space, each with which of the shapes dividing it the cell is inside (in their
/// order).
pub type Cells<S> = Vec<(Vec<bool>, S)>;

/// What [`trimmed_faces`] and [`trimming_fails`] need of the kernel. A pipe swept along a
/// spine of pieces meeting at corners: each piece swept on its own (`sweep(k)`, a shell);
/// at a corner the section, where it reaches inside the corner, makes the two pieces' sweeps
/// cross there, and each is to end where the other crosses it.
pub trait CornerOps {
    type S: Copy;
    /// Piece `k`'s sweep.
    fn sweep(&self, k: usize) -> Self::S;
    /// The cells the shapes divide space into: for each, which of the shapes it is inside
    /// (in their order) and the cell.
    fn cells(&mut self, shapes: &[Self::S]) -> Result<Cells<Self::S>, String>;
    /// A shape's faces.
    fn faces(&self, s: Self::S) -> Vec<Self::S>;
    /// A face's area.
    fn area(&self, face: Self::S) -> f64;
    /// Whether `face` (of piece `k`'s sweep) runs on past corner `corner` into its inside:
    /// it has an edge lying on the section of the pipe at that corner, on the corner's
    /// inside. `corner` is `k − 1` (the corner before piece `k`) or `k` (the one after).
    fn past(&self, face: Self::S, k: usize, corner: usize) -> bool;
    /// The section at corner `k`, less what of it lies inside the corner where `trimmed`;
    /// turned round the corner's axis through its angle: the faces it sweeps (the knee).
    fn knee(&mut self, k: usize, trimmed: bool) -> Result<Vec<Self::S>, String>;
}

/// R1. Whether trimming at corner `k` (between pieces `k` and `k + 1`, indices modulo
/// `n`) fails: of the cells of those two pieces' sweeps that lie inside one of them only,
/// the faces running past the corner into its inside (`past`, for the piece they are of) are
/// the ones trimming drops; it fails where one of them has the area (within `1e-7` of it,
/// relatively) of a whole face of its piece's sweep before splitting: the crossing did not
/// cut that face in two.
pub(crate) fn trimming_fails<O: CornerOps>(ops: &mut O, k: usize, n: usize) -> Result<bool, String> {
    if n < 2 {
        return Err(format!("pipe corner: {n} piece(s) have no two pieces to trim at a corner"));
    }
    let corner = k % n;
    let pieces = [corner, (corner + 1) % n];
    let shapes = pieces.map(|piece| ops.sweep(piece));
    let whole = shapes.map(|shape| -> Vec<f64> {
        ops.faces(shape).into_iter().map(|face| ops.area(face)).collect()
    });
    for (inside, cell) in split(ops, &shapes)? {
        let side = match inside[..] {
            [true, false] => 0,
            [false, true] => 1,
            _ => continue,
        };
        for face in ops.faces(cell) {
            if !ops.past(face, pieces[side], corner) {
                continue;
            }
            let area = ops.area(face);
            if whole[side].iter().any(|&w| (area - w).abs() <= SAME_AREA * w.abs()) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// How near, relatively, a face's area is to a whole face's when it was not cut.
const SAME_AREA: f64 = 1e-7;

/// The cells of `shapes`, each checked to say of every shape whether it is inside it.
fn split<O: CornerOps>(ops: &mut O, shapes: &[O::S]) -> Result<Cells<O::S>, String> {
    let cells = ops.cells(shapes)?;
    if cells.iter().any(|(inside, _)| inside.len() != shapes.len()) {
        return Err("pipe corner: a cell does not say which of the shapes it is inside".to_string());
    }
    Ok(cells)
}

/// R2. The faces of piece `k` of `n` (`closed`: the spine closes, piece 0 following piece
/// n − 1) where it is trimmed at a corner other than in the plane bisecting it: the cells
/// of its sweep split by the sweeps of the pieces it is trimmed against (the one before
/// where `trimmed_before`, the one after where `trimmed_after`) that lie inside its sweep and
/// no other; of those, the faces that do not run on past a trimmed corner into its inside.
pub(crate) fn trimmed_faces<O: CornerOps>(ops: &mut O, k: usize, n: usize, trimmed_before: bool, trimmed_after: bool) -> Result<Vec<O::S>, String> {
    if k >= n {
        return Err(format!("pipe corner: no piece {k} among {n}"));
    }
    // The pieces to trim against, and the corners where they are met.
    let mut others = Vec::new();
    let mut corners = Vec::new();
    if trimmed_before {
        let before = (k + n - 1) % n;
        others.push(before);
        corners.push(before);
    }
    if trimmed_after {
        others.push((k + 1) % n);
        corners.push(k);
    }
    if others.contains(&k) {
        return Err("pipe corner: a piece cannot be trimmed against itself".to_string());
    }
    // Of two pieces closing on each other, the other one is met at both corners.
    others.dedup();

    let mut shapes = vec![ops.sweep(k)];
    shapes.extend(others.iter().map(|&piece| ops.sweep(piece)));
    let mut kept = Vec::new();
    for (inside, cell) in split(ops, &shapes)? {
        if !inside[0] || inside[1..].contains(&true) {
            continue;
        }
        for face in ops.faces(cell) {
            if !corners.iter().any(|&corner| ops.past(face, k, corner)) {
                kept.push(face);
            }
        }
    }
    Ok(kept)
}

/// R3. The knee at corner `k`: the faces the section sweeps turning round it, trimmed to
/// what lies outside the corner where `trimmed`.
pub(crate) fn knee<O: CornerOps>(ops: &mut O, k: usize, trimmed: bool) -> Result<Vec<O::S>, String> {
    ops.knee(k, trimmed)
}
