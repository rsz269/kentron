//! Typed generational ids.
//!
//! An id is `(model, index, generation)`. `model` is the serial number of the model that
//! issued it (unique per process, see `Model::serial`), so an id used with another model
//! is detected. `index` names a slot in the arena of the id's kind; `generation` is the
//! number of times that slot has been released before the entity was stored in it. A
//! slot's generation is incremented whenever its entity is released, so an id kept from
//! before a release never matches the slot again (see `arena.rs`).

use std::fmt;

/// The kinds of topological entity, roughly from the bottom of the structure to the top.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Kind {
    Vertex,
    Edge,
    Wire,
    EdgeUse,
    Loop,
    Face,
    Shell,
    Solid,
    SolidGroup,
    Compound,
}

/// Number of kinds.
pub(crate) const KINDS: usize = 10;

impl Kind {
    /// Every kind, bottom to top.
    pub const ALL: [Kind; KINDS] = [
        Kind::Vertex,
        Kind::Edge,
        Kind::Wire,
        Kind::EdgeUse,
        Kind::Loop,
        Kind::Face,
        Kind::Shell,
        Kind::Solid,
        Kind::SolidGroup,
        Kind::Compound,
    ];

    /// Whether an entity of kind `self` can have an entity of kind `other` somewhere below
    /// it (boundary or embedded). Used to prune traversals. O(1).
    pub fn can_contain(self, other: Kind) -> bool {
        use Kind::*;
        match self {
            Vertex => false,
            Edge => other == Vertex,
            Wire | EdgeUse => matches!(other, Edge | Vertex),
            Loop => matches!(other, EdgeUse | Edge | Vertex),
            Face => matches!(other, Loop | EdgeUse | Edge | Vertex),
            Shell => matches!(other, Face | Loop | EdgeUse | Edge | Vertex),
            Solid => matches!(other, Shell | Face | Loop | EdgeUse | Edge | Vertex),
            SolidGroup => matches!(other, Solid | Shell | Face | Loop | EdgeUse | Edge | Vertex),
            Compound => true,
        }
    }
}

/// Behaviour shared by the typed id types.
pub trait TypedId: Copy + Eq + Into<AnyId> {
    /// The kind this id type names.
    const KIND: Kind;
    /// The typed id inside `id`, if `id` is of this kind. O(1).
    fn from_any(id: AnyId) -> Option<Self>;
    /// Serial number of the model that issued the id.
    fn model(self) -> u32;
    /// Slot index in the arena.
    fn index(self) -> u32;
    /// Generation of the slot when the entity was stored.
    fn generation(self) -> u32;
}

macro_rules! typed_id {
    ($(#[$doc:meta])* $name:ident, $variant:ident) => {
        $(#[$doc])*
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
        pub struct $name {
            pub(crate) model: u32,
            pub(crate) index: u32,
            pub(crate) generation: u32,
        }

        impl $name {
            /// The same slot and generation, issued by model `model` (for `Model::duplicate`).
            pub(crate) fn with_model(self, model: u32) -> Self {
                $name { model, ..self }
            }
        }

        impl From<$name> for AnyId {
            fn from(id: $name) -> AnyId {
                AnyId::$variant(id)
            }
        }

        impl TypedId for $name {
            const KIND: Kind = Kind::$variant;
            fn from_any(id: AnyId) -> Option<Self> {
                match id {
                    AnyId::$variant(x) => Some(x),
                    _ => None,
                }
            }
            fn model(self) -> u32 {
                self.model
            }
            fn index(self) -> u32 {
                self.index
            }
            fn generation(self) -> u32 {
                self.generation
            }
        }
    };
}

typed_id!(
    /// Names a vertex.
    VertexId, Vertex);
typed_id!(
    /// Names an edge.
    EdgeId, Edge);
typed_id!(
    /// Names a free-standing wire (ordered chain of directed edges).
    WireId, Wire);
typed_id!(
    /// Names one use of an edge by a face (in a loop, or embedded in the face).
    EdgeUseId, EdgeUse);
typed_id!(
    /// Names a loop of edge uses.
    LoopId, Loop);
typed_id!(
    /// Names a face.
    FaceId, Face);
typed_id!(
    /// Names a shell.
    ShellId, Shell);
typed_id!(
    /// Names a solid.
    SolidId, Solid);
typed_id!(
    /// Names a solid group (solids sharing faces).
    SolidGroupId, SolidGroup);
typed_id!(
    /// Names a compound.
    CompoundId, Compound);

/// An id of any kind.
///
/// Ordering (`Ord`) is by kind, then model, index and generation; it is used nowhere for
/// the order of results, but callers may use it to sort deterministically within a run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum AnyId {
    Vertex(VertexId),
    Edge(EdgeId),
    Wire(WireId),
    EdgeUse(EdgeUseId),
    Loop(LoopId),
    Face(FaceId),
    Shell(ShellId),
    Solid(SolidId),
    SolidGroup(SolidGroupId),
    Compound(CompoundId),
}

macro_rules! on_any {
    ($id:expr, $x:ident => $body:expr) => {
        match $id {
            AnyId::Vertex($x) => $body,
            AnyId::Edge($x) => $body,
            AnyId::Wire($x) => $body,
            AnyId::EdgeUse($x) => $body,
            AnyId::Loop($x) => $body,
            AnyId::Face($x) => $body,
            AnyId::Shell($x) => $body,
            AnyId::Solid($x) => $body,
            AnyId::SolidGroup($x) => $body,
            AnyId::Compound($x) => $body,
        }
    };
}

impl AnyId {
    /// The kind of entity this id names. O(1); does not consult any model.
    pub fn kind(self) -> Kind {
        match self {
            AnyId::Vertex(_) => Kind::Vertex,
            AnyId::Edge(_) => Kind::Edge,
            AnyId::Wire(_) => Kind::Wire,
            AnyId::EdgeUse(_) => Kind::EdgeUse,
            AnyId::Loop(_) => Kind::Loop,
            AnyId::Face(_) => Kind::Face,
            AnyId::Shell(_) => Kind::Shell,
            AnyId::Solid(_) => Kind::Solid,
            AnyId::SolidGroup(_) => Kind::SolidGroup,
            AnyId::Compound(_) => Kind::Compound,
        }
    }

    fn raw(self) -> (u32, u32, u32) {
        on_any!(self, i => (i.model, i.index, i.generation))
    }

    pub(crate) fn with_model(self, model: u32) -> AnyId {
        on_any!(self, i => AnyId::from(i.with_model(model)))
    }

    /// Serial number of the issuing model. O(1).
    pub fn model(self) -> u32 {
        self.raw().0
    }

    /// Slot index. O(1).
    pub fn index(self) -> u32 {
        self.raw().1
    }

    /// Slot generation. O(1).
    pub fn generation(self) -> u32 {
        self.raw().2
    }

    /// The typed id, if this id is of kind `I::KIND`. O(1).
    pub fn typed<I: TypedId>(self) -> Option<I> {
        I::from_any(self)
    }
}

impl fmt::Display for AnyId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:?}#{}.{}@{}", self.kind(), self.index(), self.generation(), self.model())
    }
}
