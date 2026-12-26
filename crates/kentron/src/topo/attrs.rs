//! Attributes of entities and of stored references (requirement 4 of round 5).
//!
//! Attributes are kept in two side tables of the model rather than in the entity
//! records, so that the many entities without attributes pay nothing:
//!
//! * entity attributes, keyed by the entity's id;
//! * reference attributes, keyed by the *reference slot* of a stored reference (a child
//!   reference held by a shell, solid, solid group or compound). A slot number is given
//!   to a stored reference the first time attributes are set on it, is never reused, and
//!   is renewed (with the attributes cloned) whenever the reference is copied, so two
//!   stored references never share attributes.
//!
//! Both tables are hash maps used only for lookup; no result order depends on them.

use std::collections::{BTreeMap, HashSet};

use crate::topo::error::{Error, Result};
use crate::topo::ids::{AnyId, Kind};
use crate::topo::model::Model;
use crate::topo::entities::Ref;

/// A colour, red, green, blue and alpha, each in 0..=1 by convention (not enforced).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rgba {
    pub r: f32,
    pub g: f32,
    pub b: f32,
    pub a: f32,
}

/// The value of a key/value attribute.
#[derive(Debug, Clone, PartialEq)]
pub enum AttrValue {
    Bool(bool),
    Int(i64),
    Real(f64),
    Text(String),
}

/// A small set of attributes: an optional name, an optional colour, and further
/// key/value pairs (kept sorted by key, so their order is deterministic).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Attributes {
    pub name: Option<String>,
    pub colour: Option<Rgba>,
    pub values: BTreeMap<String, AttrValue>,
}

impl Attributes {
    /// Attributes with only a name.
    pub fn named(name: impl Into<String>) -> Attributes {
        Attributes { name: Some(name.into()), ..Attributes::default() }
    }

    /// The same attributes with a colour.
    pub fn with_colour(self, colour: Rgba) -> Attributes {
        Attributes { colour: Some(colour), ..self }
    }

    /// The same attributes with one more key/value pair (replacing an equal key).
    pub fn with_value(mut self, key: impl Into<String>, value: AttrValue) -> Attributes {
        self.values.insert(key.into(), value);
        self
    }

    /// Whether there is nothing in it.
    pub fn is_empty(&self) -> bool {
        self.name.is_none() && self.colour.is_none() && self.values.is_empty()
    }
}

fn is_container(kind: Kind) -> bool {
    matches!(kind, Kind::Shell | Kind::Solid | Kind::SolidGroup | Kind::Compound)
}

impl Model {
    /// Attributes of an entity, if any. O(1).
    pub fn attributes(&self, id: AnyId) -> Result<Option<&Attributes>> {
        self.kind_of(id)?;
        Ok(self.attrs.get(&id))
    }

    /// Sets (or, with `None` or empty attributes, removes) an entity's attributes.
    /// Restamps the entity (caches of values derived from attributes see the change).
    /// O(1) plus the size of the attributes.
    pub fn set_attributes(&mut self, id: AnyId, attributes: Option<Attributes>) -> Result<()> {
        self.kind_of(id)?;
        let stamp = self.tick();
        self.restamp(id, stamp);
        match attributes {
            Some(a) if !a.is_empty() => {
                self.attrs.insert(id, a);
            }
            _ => {
                self.attrs.remove(&id);
            }
        }
        Ok(())
    }

    /// Attributes of the stored reference at position `index` of `parent`'s children
    /// (positions as in [`Model::children`]); `parent` must be a shell, solid, solid group
    /// or compound. O(number of children of `parent`).
    pub fn ref_attributes(&self, parent: AnyId, index: usize) -> Result<Option<&Attributes>> {
        let slot = self.stored_slot(parent, index)?;
        Ok(if slot == 0 { None } else { self.ref_attrs.get(&slot) })
    }

    /// Attributes of the stored reference that a [`Ref`] came from: a `Ref` returned by
    /// [`Model::children`] of a container, or an occurrence from [`Model::refs_below`]
    /// reached through a container's reference. `None` for references built by the
    /// caller. O(1).
    pub fn attributes_of_ref(&self, r: &Ref) -> Option<&Attributes> {
        if r.slot == 0 {
            None
        } else {
            self.ref_attrs.get(&r.slot)
        }
    }

    /// Sets (or removes) the attributes of the stored reference at `index` of `parent`.
    /// Restamps `parent`. O(number of children of `parent`) plus the size of the
    /// attributes.
    pub fn set_ref_attributes(&mut self, parent: AnyId, index: usize, attributes: Option<Attributes>) -> Result<()> {
        let old = self.stored_slot(parent, index)?;
        let stamp = self.tick();
        self.restamp(parent, stamp);
        match attributes {
            Some(a) if !a.is_empty() => {
                let slot = if old == 0 { self.new_slot() } else { old };
                self.ref_attrs.insert(slot, a);
                if old == 0 {
                    self.stored_ref_mut(parent, index)?.set_slot(slot);
                }
            }
            _ => {
                self.ref_attrs.remove(&old);
            }
        }
        Ok(())
    }

    fn stored_slot(&self, parent: AnyId, index: usize) -> Result<u64> {
        self.kind_of(parent)?;
        if !is_container(parent.kind()) {
            return Err(Error::NotAllowed("only shells, solids, solid groups and compounds store references with attributes"));
        }
        let kids = self.children(parent)?;
        let len = kids.len();
        kids.get(index).map(|r| r.slot).ok_or(Error::IndexOutOfRange { index, len })
    }

    pub(crate) fn new_slot(&mut self) -> u64 {
        self.next_slot += 1;
        self.next_slot
    }

    /// After `to` was created as a copy of `from` (same model): copies `from`'s entity
    /// attributes to `to`, and gives every attributed stored reference of `to` a fresh
    /// slot with a clone of its attributes. O(attributes + children of `to`).
    pub(crate) fn carry_attributes(&mut self, from: AnyId, to: AnyId) {
        if let Some(a) = self.attrs.get(&from).cloned() {
            self.attrs.insert(to, a);
        }
        self.renew_slots(to, None);
    }

    /// Gives every attributed stored reference of container `id` a fresh slot, cloning the
    /// attributes from `source` (another model) or, when `None`, from this model.
    pub(crate) fn renew_slots(&mut self, id: AnyId, source: Option<&Model>) {
        let n = match self.child_count(id) {
            Ok(n) if is_container(id.kind()) => n,
            _ => return,
        };
        for i in 0..n {
            let old = match self.stored_ref_mut(id, i) {
                Ok(r) => r.slot(),
                Err(_) => continue,
            };
            if old == 0 {
                continue;
            }
            let table = match source {
                Some(src) => &src.ref_attrs,
                None => &self.ref_attrs,
            };
            let attrs = table.get(&old).cloned();
            let new = match attrs {
                Some(a) => {
                    let s = self.new_slot();
                    self.ref_attrs.insert(s, a);
                    s
                }
                None => 0,
            };
            if let Ok(mut r) = self.stored_ref_mut(id, i) {
                r.set_slot(new);
            }
        }
    }

    /// Drops attribute records that no live entity or stored reference uses any more.
    /// Called by `reclaim`. O(total stored references + attribute records).
    pub(crate) fn sweep_attributes(&mut self) {
        let dead: Vec<AnyId> = self.attrs.keys().copied().filter(|id| !self.is_live(*id)).collect();
        for id in dead {
            self.attrs.remove(&id);
        }
        let mut used: HashSet<u64> = HashSet::new();
        let mut buf = Vec::new();
        for id in self.live_ids() {
            if is_container(id.kind()) && self.children_into(id, &mut buf).is_ok() {
                used.extend(buf.iter().map(|r| r.slot).filter(|s| *s != 0));
            }
        }
        self.ref_attrs.retain(|slot, _| used.contains(slot));
    }
}
