//! History: which result entities came from which input entities.
//!
//! Operations that create or change entities return their records (`Vec<Record>`); a
//! caller that wants to keep history pushes them as one [`Step`] into a [`History`]. The
//! history is a separate value from the model so that callers decide what to keep and for
//! how long; it holds ids only. Because ids are generational and never reissued, an id in
//! the history can never come to mean a different entity, even after reclamation.

use std::collections::{HashMap, HashSet, VecDeque};

use crate::topo::ids::AnyId;

/// How an output relates to an input.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Relation {
    /// The output is a new entity made from the input (e.g. a copy, or a face swept from
    /// an edge); the input still exists.
    MadeFrom,
    /// The input was changed into the output (the output replaces it in the result).
    ChangedInto,
    /// The input has no counterpart in the result.
    Deleted,
}

/// One relation between an input entity and an output entity (none for `Deleted`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Record {
    pub relation: Relation,
    pub input: AnyId,
    pub output: Option<AnyId>,
}

impl Record {
    pub fn new(relation: Relation, input: AnyId, output: Option<AnyId>) -> Record {
        Record { relation, input, output }
    }
    /// `output` was made from `input`.
    pub fn made_from(input: AnyId, output: AnyId) -> Record {
        Record::new(Relation::MadeFrom, input, Some(output))
    }
    /// `input` was changed into `output`.
    pub fn changed_into(input: AnyId, output: AnyId) -> Record {
        Record::new(Relation::ChangedInto, input, Some(output))
    }
    /// `input` was deleted.
    pub fn deleted(input: AnyId) -> Record {
        Record::new(Relation::Deleted, input, None)
    }
}

/// The records of one operation.
#[derive(Debug, Clone, PartialEq)]
pub struct Step {
    pub label: String,
    pub records: Vec<Record>,
}

/// An append-only list of steps with indexes from output to records and from input to
/// records.
#[derive(Debug, Clone, Default)]
pub struct History {
    steps: Vec<Step>,
    by_output: HashMap<AnyId, Vec<(usize, usize)>>,
    by_input: HashMap<AnyId, Vec<(usize, usize)>>,
}

impl History {
    pub fn new() -> History {
        History::default()
    }

    /// Appends one step; returns its number. O(number of records).
    pub fn push_step(&mut self, label: impl Into<String>, records: Vec<Record>) -> usize {
        let s = self.steps.len();
        for (i, r) in records.iter().enumerate() {
            self.by_input.entry(r.input).or_default().push((s, i));
            if let Some(o) = r.output {
                self.by_output.entry(o).or_default().push((s, i));
            }
        }
        self.steps.push(Step { label: label.into(), records });
        s
    }

    /// All steps, oldest first. O(1).
    pub fn steps(&self) -> &[Step] {
        &self.steps
    }

    fn collect(&self, list: Option<&Vec<(usize, usize)>>) -> Vec<(usize, Record)> {
        list.map(|v| v.iter().map(|&(s, i)| (s, self.steps[s].records[i])).collect())
            .unwrap_or_default()
    }

    /// The records whose output is `output`, with their step numbers, oldest first.
    /// O(number of such records).
    pub fn sources(&self, output: AnyId) -> Vec<(usize, Record)> {
        self.collect(self.by_output.get(&output))
    }

    /// The records whose input is `input`, with their step numbers, oldest first.
    /// O(number of such records).
    pub fn targets(&self, input: AnyId) -> Vec<(usize, Record)> {
        self.collect(self.by_input.get(&input))
    }

    /// Whether some step recorded `input` as deleted. O(number of records about it).
    pub fn was_deleted(&self, input: AnyId) -> bool {
        self.targets(input).iter().any(|(_, r)| r.relation == Relation::Deleted)
    }

    fn closure(&self, start: AnyId, backward: bool) -> Vec<AnyId> {
        let map = if backward { &self.by_output } else { &self.by_input };
        let mut seen = HashSet::new();
        seen.insert(start);
        let mut queue = VecDeque::new();
        queue.push_back(start);
        let mut out = Vec::new();
        while let Some(id) = queue.pop_front() {
            if let Some(list) = map.get(&id) {
                for &(s, i) in list {
                    let r = &self.steps[s].records[i];
                    let next = if backward { Some(r.input) } else { r.output };
                    if let Some(n) = next {
                        if seen.insert(n) {
                            out.push(n);
                            queue.push_back(n);
                        }
                    }
                }
            }
        }
        out
    }

    /// Every entity that `result` came from, directly or through any number of steps,
    /// each once, nearest first (breadth-first, records in step and record order).
    /// O(number of records visited).
    pub fn origins(&self, result: AnyId) -> Vec<AnyId> {
        self.closure(result, true)
    }

    /// The origins of `result` that themselves came from nothing recorded: the original
    /// inputs. If `result` has no origins, it is its own (and only) first origin.
    /// O(number of records visited).
    pub fn first_origins(&self, result: AnyId) -> Vec<AnyId> {
        let all = self.origins(result);
        if all.is_empty() {
            return vec![result];
        }
        all.into_iter().filter(|id| !self.by_output.contains_key(id)).collect()
    }

    /// Every entity that came from `input`, directly or through any number of steps,
    /// each once, nearest first. O(number of records visited).
    pub fn results(&self, input: AnyId) -> Vec<AnyId> {
        self.closure(input, false)
    }
}
