//! L1: splitting an edge in two in the loops and wires that use it.
//!
//! The work has two stages. First everything is read and checked: the edge, the vertex,
//! the parameter, and every place where the edge is used (a position in a loop, with the
//! use's direction, 2D curve and 2D range; or a position in a wire, with its direction).
//! Only then is the model changed: the two halves are made, and at each place the old
//! entry is taken out and the two halves put in, in the place's direction of travel.
//! Places are changed from the last to the first, so that the positions read in the
//! first stage stay right while a loop or wire grows.

#[allow(unused_imports)]
use crate::geometry::{ParametricCurve, ParametricSurface};
use crate::geometry::curve2::Curve2;
use crate::topo::{AnyId, EdgeId, Error, LoopId, Model, Ref, Result, VertexId, WireId};

use super::param2::map_param;

/// One place where the edge being split is used.
enum Place {
    /// Position `index` of loop `lp`, with what the old use carried. `ranges` are the
    /// halves' own 2D ranges when the old use had an own range.
    InLoop { lp: LoopId, index: usize, reversed: bool, curve2: Option<Curve2>, ranges: Option<((f64, f64), (f64, f64))> },
    /// Position `index` of wire `wire`.
    InWire { wire: WireId, index: usize, reversed: bool },
}

/// The public L1 operation: splits `edge` in every loop and every wire of the model,
/// found with `Model::live_ids` (every live entity, by kind then slot, so the order is
/// deterministic). Every loop owned by a face or not is included; embedded uses belong to
/// no loop and so are left alone. Cost: the listing (O(slots)) plus one look at each
/// loop's edge uses and each wire's edges.
pub(crate) fn split_everywhere(model: &mut Model, edge: EdgeId, vertex: VertexId, parameter: f64) -> Result<(EdgeId, EdgeId)> {
    check_request(model, edge, vertex, parameter)?;
    let mut loops = Vec::new();
    let mut wires = Vec::new();
    for id in model.live_ids() {
        match id {
            AnyId::Loop(lp) => loops.push(lp),
            AnyId::Wire(w) => wires.push(w),
            _ => {}
        }
    }
    split_in(model, &loops, &wires, edge, vertex, parameter)
}

/// The documented refusals: a stale or foreign edge or vertex, a parameter not strictly
/// inside the edge's range (NaN included), and a degenerate edge split at another vertex
/// than its own (its halves could not be degenerate edges).
fn check_request(model: &Model, edge: EdgeId, vertex: VertexId, parameter: f64) -> Result<()> {
    let e = model.edge(edge)?;
    model.vertex(vertex)?;
    let (a, b) = e.range();
    if !(parameter > a && parameter < b) {
        return Err(Error::InvalidValue("the split parameter must lie strictly inside the edge's range"));
    }
    if e.curve().is_none() && vertex != e.start() {
        return Err(Error::InvalidValue("a degenerate edge can only be split at its own vertex"));
    }
    Ok(())
}

/// The two parts of a use's own 2D range when its edge is split at `parameter`: the split
/// point in 2D corresponds to `parameter` under the map from the edge's range to the 2D
/// range (exactly `parameter` when the two ranges are equal).
fn split_range2(range2: (f64, f64), range3: (f64, f64), parameter: f64) -> Result<((f64, f64), (f64, f64))> {
    let q = map_param(parameter, range3, range2);
    if q > range2.0 && q < range2.1 {
        Ok(((range2.0, q), (q, range2.1)))
    } else {
        Err(Error::InvalidValue("the split point falls on an end of a use's 2D range"))
    }
}

/// Splits `edge` in the given loops and wires (each listed once). Checks everything
/// before changing anything.
fn split_in(
    model: &mut Model,
    loops: &[LoopId],
    wires: &[WireId],
    edge: EdgeId,
    vertex: VertexId,
    parameter: f64,
) -> Result<(EdgeId, EdgeId)> {
    let (start, end, curve, range, tolerance) = {
        let e = model.edge(edge)?;
        (e.start(), e.end(), e.curve().cloned(), e.range(), e.tolerance())
    };

    let mut places = Vec::new();
    for &lp in loops {
        for (index, &u) in model.loop_(lp)?.uses().iter().enumerate() {
            let eu = model.edge_use(u)?;
            if eu.edge() != edge {
                continue;
            }
            let ranges = match eu.curve2_range() {
                None => None,
                Some(r2) => Some(split_range2(r2, range, parameter)?),
            };
            places.push(Place::InLoop { lp, index, reversed: eu.reversed(), curve2: eu.curve2().cloned(), ranges });
        }
    }
    for &wire in wires {
        for (index, d) in model.wire(wire)?.edges().iter().enumerate() {
            if d.id == edge {
                places.push(Place::InWire { wire, index, reversed: d.reversed });
            }
        }
    }

    let first = model.add_edge(start, vertex, curve.clone(), (range.0, parameter), tolerance)?;
    let second = model.add_edge(vertex, end, curve, (parameter, range.1), tolerance)?;

    for place in places.iter().rev() {
        match place {
            Place::InLoop { lp, index, reversed, curve2, ranges } => {
                let parent = AnyId::from(*lp);
                model.remove_child(parent, *index)?;
                let h1 = model.add_edge_use(first, *reversed, curve2.clone())?;
                let h2 = model.add_edge_use(second, *reversed, curve2.clone())?;
                if let Some((r1, r2)) = ranges {
                    model.set_edge_use_curve2_range(h1, Some(*r1))?;
                    model.set_edge_use_curve2_range(h2, Some(*r2))?;
                }
                let (x, y) = if *reversed { (h2, h1) } else { (h1, h2) };
                model.insert_child(parent, *index, Ref::to(x))?;
                model.insert_child(parent, *index + 1, Ref::to(y))?;
            }
            Place::InWire { wire, index, reversed } => {
                let parent = AnyId::from(*wire);
                model.remove_child(parent, *index)?;
                let (x, y) = if *reversed { (second, first) } else { (first, second) };
                model.insert_child(parent, *index, Ref::oriented(x, *reversed))?;
                model.insert_child(parent, *index + 1, Ref::oriented(y, *reversed))?;
            }
        }
    }
    Ok((first, second))
}
