//! Per-entity cache of derived values (bounding boxes, meshes, ...).
//!
//! **Validity rule.** Every entity carries a stamp: the model clock value of its last
//! change (its own data or its list of children). A value cached for entity `e` stores
//! the largest stamp found at or below `e` when it was stored. Any later change at or
//! below `e` gives some entity in that subtree a strictly larger stamp (a changed entity
//! is restamped; replacing or removing a child restamps the parent), so the cached value
//! is valid exactly while the subtree's largest stamp has not grown. A reclaimed `e` is
//! stale (its generation moved on) and never matches.
//!
//! **Fast path.** Recomputing the subtree's largest stamp costs O(size of subtree), so
//! each entry also remembers the model epoch at which it was last confirmed. While the
//! model has not been mutated since, a lookup is O(1). After any mutation, the first
//! lookup per entry re-confirms in O(size of subtree) and then is O(1) again.
//!
//! A cache belongs to one model: do not use it with another model.

use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::topo::error::{Error, Result};
use crate::topo::ids::AnyId;
use crate::topo::model::Model;

struct Entry<V> {
    value: V,
    stamp: u64,
    confirmed_at: AtomicU64,
}

/// A cache of values of type `V`, one per entity. `Sync` when `V` is, so several readers
/// may consult it at once while holding `&Model`.
pub struct DerivedCache<V> {
    entries: HashMap<AnyId, Entry<V>>,
}

impl<V> Default for DerivedCache<V> {
    fn default() -> Self {
        DerivedCache { entries: HashMap::new() }
    }
}

impl<V> DerivedCache<V> {
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of entries, valid or not. O(1).
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Stores `value` for `id`, computed from the model as it is now.
    /// O(size of the subtree of `id`).
    pub fn insert(&mut self, model: &Model, id: AnyId, value: V) -> Result<()> {
        let stamp = model.subtree_stamp(id)?;
        let confirmed_at = AtomicU64::new(model.epoch());
        self.entries.insert(id, Entry { value, stamp, confirmed_at });
        Ok(())
    }

    /// The value for `id` if one is stored and nothing at or below `id` has changed since.
    /// O(1) if the model was not mutated since this entry was last confirmed, otherwise
    /// O(size of the subtree of `id`).
    pub fn get(&self, model: &Model, id: AnyId) -> Option<&V> {
        let e = self.entries.get(&id)?;
        let epoch = model.epoch();
        if e.confirmed_at.load(Ordering::Acquire) == epoch {
            return Some(&e.value);
        }
        match model.subtree_stamp(id) {
            Ok(s) if s <= e.stamp => {
                e.confirmed_at.store(epoch, Ordering::Release);
                Some(&e.value)
            }
            _ => None,
        }
    }

    /// The valid value for `id`, computing and storing it with `compute` if needed.
    /// Cost: as [`DerivedCache::get`], plus `compute` and an insert on a miss.
    pub fn get_or_compute(&mut self, model: &Model, id: AnyId, compute: impl FnOnce(&Model) -> V) -> Result<&V> {
        if self.get(model, id).is_none() {
            let value = compute(model);
            self.insert(model, id, value)?;
        }
        self.entries.get(&id).map(|e| &e.value).ok_or(Error::Stale(id))
    }

    /// Removes the entry for `id`. O(1).
    pub fn remove(&mut self, id: AnyId) -> Option<V> {
        self.entries.remove(&id).map(|e| e.value)
    }

    /// Drops every entry that is no longer valid. O(Σ size of the cached subtrees).
    pub fn purge(&mut self, model: &Model) {
        self.entries
            .retain(|id, e| matches!(model.subtree_stamp(*id), Ok(s) if s <= e.stamp));
    }

    /// Drops every entry. O(entries).
    pub fn clear(&mut self) {
        self.entries.clear();
    }
}
