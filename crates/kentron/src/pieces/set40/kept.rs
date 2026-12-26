use std::collections::HashMap;

/// A piece that a boolean operation left.
#[derive(Debug, Clone, PartialEq)]
pub struct Part {
    /// The body it came from; the number of bodies if it came from none.
    pub argument: usize,
    /// 3 solid, 2 face or shell, 1 edge or wire, 0 vertex.
    pub dimension: u8,
    pub id: u64,
    /// The identities of the edges and vertices in it.
    pub below: Vec<u64>,
}

/// The indices of the parts that belong in the result, in the order of the bodies and, within a body, as given.
/// Edges and vertices that are also in a part of higher dimension are left out.
pub fn kept(parts: &[Part]) -> Vec<usize> {
    let mut highest_owner: HashMap<u64, u8> = HashMap::new();
    for part in parts {
        for &id in &part.below {
            let highest = highest_owner.entry(id).or_insert(part.dimension);
            *highest = part.dimension.max(*highest);
        }
    }
    let given_already = |part: &Part| part.dimension < 2 && highest_owner.get(&part.id).is_some_and(|&d| d > part.dimension);
    let mut indices: Vec<usize> = (0..parts.len()).filter(|&i| !given_already(&parts[i])).collect();
    indices.sort_by_key(|&i| parts[i].argument); // keeps the given order within a body
    indices
}

#[cfg(test)]
mod tests {
    use super::{kept, Part};

    fn part(argument: usize, dimension: u8, id: u64, below: &[u64]) -> Part {
        Part { argument, dimension, id, below: below.to_vec() }
    }

    #[test]
    fn order_of_bodies_then_given_order() {
        let parts = [part(2, 3, 1, &[]), part(0, 0, 2, &[]), part(1, 2, 3, &[]), part(0, 3, 4, &[]), part(1, 3, 5, &[])];
        assert_eq!(kept(&parts), [1, 3, 2, 4, 0]);
    }

    #[test]
    fn contained_edges_and_vertices_are_left_out() {
        let parts = [
            part(0, 1, 10, &[20, 21]), // in the face
            part(0, 0, 20, &[]),       // in the edge and the face
            part(0, 0, 22, &[]),       // only in the lone edge 11
            part(1, 1, 11, &[22, 23]), // lone
            part(1, 0, 24, &[]),       // lone
            part(1, 2, 30, &[10, 20, 21]),
        ];
        assert_eq!(kept(&parts), [3, 4, 5]);
    }

    #[test]
    fn everything_else_is_kept() {
        // An edge in a wire is not in a part of higher dimension; faces and solids are never left out.
        let parts = [part(0, 1, 1, &[5]), part(0, 1, 2, &[1, 5]), part(0, 2, 3, &[]), part(0, 3, 4, &[3]), part(0, 1, 1, &[5])];
        assert_eq!(kept(&parts), [0, 1, 2, 3, 4]);
        assert!(kept(&[]).is_empty());
    }
}
