//! A slot arena with generations and a free list.
//!
//! Technique: generational indices (slot index + generation counter checked on every
//! access), with a LIFO free list of released slots. This is a general data-structure
//! technique, not taken from any modelling kernel.

#[derive(Debug, Clone)]
pub(crate) struct Slot<T> {
    pub(crate) generation: u32,
    pub(crate) value: Option<T>,
}

#[derive(Debug, Clone)]
pub(crate) struct Arena<T> {
    pub(crate) slots: Vec<Slot<T>>,
    free: Vec<u32>,
    live: usize,
}

impl<T> Arena<T> {
    pub(crate) fn new() -> Self {
        Arena { slots: Vec::new(), free: Vec::new(), live: 0 }
    }

    /// Stores `value`; returns `(index, generation)`, or `None` if the arena already has
    /// 2^32 - 1 slots. Reuses the most recently released slot first. O(1) amortised.
    pub(crate) fn insert(&mut self, value: T) -> Option<(u32, u32)> {
        if let Some(index) = self.free.pop() {
            if let Some(slot) = self.slots.get_mut(index as usize) {
                slot.value = Some(value);
                self.live += 1;
                return Some((index, slot.generation));
            }
        }
        if self.slots.len() >= u32::MAX as usize {
            return None;
        }
        let index = self.slots.len() as u32;
        self.slots.push(Slot { generation: 0, value: Some(value) });
        self.live += 1;
        Some((index, 0))
    }

    /// The value at `index` if the slot is occupied and its generation is `generation`. O(1).
    pub(crate) fn get(&self, index: u32, generation: u32) -> Option<&T> {
        match self.slots.get(index as usize) {
            Some(s) if s.generation == generation => s.value.as_ref(),
            _ => None,
        }
    }

    /// Mutable counterpart of [`Arena::get`]. O(1).
    pub(crate) fn get_mut(&mut self, index: u32, generation: u32) -> Option<&mut T> {
        match self.slots.get_mut(index as usize) {
            Some(s) if s.generation == generation => s.value.as_mut(),
            _ => None,
        }
    }

    /// Releases the slot at `index`. Its generation is incremented so that every id issued
    /// for the released value becomes stale. A slot whose generation would overflow is
    /// retired (never reused) instead. O(1).
    pub(crate) fn remove(&mut self, index: u32) -> Option<T> {
        let slot = self.slots.get_mut(index as usize)?;
        let value = slot.value.take()?;
        self.live -= 1;
        if slot.generation < u32::MAX {
            slot.generation += 1;
            self.free.push(index);
        }
        Some(value)
    }

    /// Number of live values. O(1).
    pub(crate) fn len(&self) -> usize {
        self.live
    }

    /// Number of slots, live or free. O(1).
    pub(crate) fn capacity(&self) -> usize {
        self.slots.len()
    }

    /// Mutable live values in slot order. O(capacity).
    pub(crate) fn values_mut(&mut self) -> impl Iterator<Item = &mut T> + '_ {
        self.slots.iter_mut().filter_map(|s| s.value.as_mut())
    }

    /// Live values in slot order. O(capacity).
    pub(crate) fn iter(&self) -> impl Iterator<Item = (u32, u32, &T)> + '_ {
        self.slots
            .iter()
            .enumerate()
            .filter_map(|(i, s)| s.value.as_ref().map(|v| (i as u32, s.generation, v)))
    }

    /// Releases every live slot whose mark is false (or missing). Returns how many were
    /// released. Slots are visited in index order, so the free list order is deterministic.
    /// O(capacity).
    pub(crate) fn sweep(&mut self, marks: &[bool]) -> usize {
        let mut released = 0;
        for i in 0..self.slots.len() {
            let occupied = self.slots[i].value.is_some();
            let marked = marks.get(i).copied().unwrap_or(false);
            if occupied && !marked {
                self.remove(i as u32);
                released += 1;
            }
        }
        released
    }
}
