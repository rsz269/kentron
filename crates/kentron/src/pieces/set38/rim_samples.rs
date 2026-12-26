//! Card 4: where on a hole's rim the height function is pinned.

/// Evenly spaced fractions, both ends included, the same number on every edge: `per_edge` of them, but at least 2, and no more
/// than keeps the total within `most` (unless 2 an edge are already more).
pub fn rim_samples(lengths: &[f64], per_edge: usize, most: usize) -> Vec<Vec<f64>> {
    if lengths.is_empty() {
        return Vec::new();
    }
    let steps = per_edge.min(most / lengths.len()).max(2) - 1;
    let fractions: Vec<f64> = (0..=steps).map(|i| i as f64 / steps as f64).collect();
    vec![fractions; lengths.len()]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ends_order_and_limit_hold_for_all_small_cases() {
        for edges in 0..12 {
            for per_edge in 0..20 {
                for most in 0..60 {
                    let samples = rim_samples(&vec![1.5; edges], per_edge, most);
                    assert_eq!(samples.len(), edges);
                    let total: usize = samples.iter().map(Vec::len).sum();
                    assert!(total <= most.max(2 * edges));
                    for edge in &samples {
                        assert_eq!(edge[0], 0.0);
                        assert_eq!(edge[edge.len() - 1], 1.0);
                        assert!(edge.windows(2).all(|pair| pair[0] < pair[1]));
                    }
                }
            }
        }
    }

    #[test]
    fn density_is_what_the_user_asked_when_there_is_room() {
        assert!(rim_samples(&[1.0, 20.0, 3.0], 7, 1000).iter().all(|edge| edge.len() == 7));
        assert!(rim_samples(&[1.0, 20.0, 3.0], 700, 30).iter().all(|edge| edge.len() == 10));
    }
}
