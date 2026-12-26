//! Whether a shell closes, written in a clean room from behavioural requirements (2026-12-22).

use std::collections::BTreeMap;

/// S1. Whether a shell closes: its edges' uses by its faces (`(edge, degenerate)`, one entry
/// for each time a face uses the edge) leave, among edges that are not degenerate, every
/// edge used at least twice; and there is at least one such edge.
pub(crate) fn shell_closes(uses: &[(u64, bool)]) -> bool {
    // For each edge that counts: whether a second use has been seen.
    let mut shared: BTreeMap<u64, bool> = BTreeMap::new();
    for &(edge, degenerate) in uses {
        if !degenerate {
            shared.entry(edge).and_modify(|again| *again = true).or_insert(false);
        }
    }
    !shared.is_empty() && shared.values().all(|&again| again)
}

#[cfg(test)]
mod tests;
