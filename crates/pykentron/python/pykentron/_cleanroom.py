"""Pieces of pykentron's CadQuery-compatible layer, written in a clean room from behavioural
requirements (2026-12-22).

Each function's docstring states what it must do. Points and vectors are 3-tuples of floats.
Functions taking `ops` reach the kernel only through it; its methods are listed in the
Protocol classes, and tests use mock implementations.
"""

import math
from typing import Any, Dict, List, Optional, Protocol, Sequence, Tuple

P3 = Tuple[float, float, float]


def _minus(p: Sequence[float], q: Sequence[float]) -> P3:
    return (p[0] - q[0], p[1] - q[1], p[2] - q[2])


def _times(v: Sequence[float], s: float) -> P3:
    return (v[0] * s, v[1] * s, v[2] * s)


def _dot(u: Sequence[float], v: Sequence[float]) -> float:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _unit(v: Sequence[float]) -> P3:
    """`v` (not zero) at unit length. Dividing by the largest component first keeps very
    long and very short vectors from overflowing or losing digits."""
    largest = max(abs(x) for x in v)
    x, y, z = (component / largest for component in v)
    length = math.hypot(x, y, z)
    # Adding 0.0 turns a negative zero into a plain one.
    return (x / length + 0.0, y / length + 0.0, z / length + 0.0)


# ----------------------------------------------------------------------------------------
# A. Small rules
# ----------------------------------------------------------------------------------------

def default_x(n: Sequence[float]) -> P3:
    """A1. The unit X axis of a coordinate system with main direction `n` (not zero, need not
    be unit) where none is given, as CadQuery users' existing models expect (which axis is a convention): square to `n`,
    without a component where `n` is smallest in absolute value (ties: y, then x, then z);
    the larger of the other two components of `n` stands, with its sign, on the axis of the
    smaller one."""
    # A quarter turn of `n` within the coordinate plane that leaves out the smallest
    # component. `min` keeps the first of equals: y, then x, then z.
    left_out = min((1, 0, 2), key=lambda axis: abs(n[axis]))
    i, j = (axis for axis in range(3) if axis != left_out)
    sense = 1.0 if abs(n[i]) > abs(n[j]) else -1.0
    turned = [0.0, 0.0, 0.0]
    turned[i] = -sense * n[j]
    turned[j] = sense * n[i]
    return _unit(turned)


def rotation_angle(q: Sequence[float]) -> float:
    """A2. The angle of the rotation a quaternion `q = (x, y, z, w)` (any length, not zero)
    stands for, about the axis `(x, y, z)`: in (-pi, pi], negative where `w < 0` (the same
    rotation's angle taken the other way round), `0` where `(x, y, z)` is zero and `w > 0`."""
    # |(x, y, z)| : |w| is sin : cos of half the angle's size, whatever q's length.
    largest = max(abs(component) for component in q)
    x, y, z, w = (component / largest for component in q)
    size = 2.0 * math.atan2(math.hypot(x, y, z), abs(w))
    if q[3] < 0.0 and size > 0.0:
        # -pi itself is outside the range; a w just below zero would round to it.
        return max(-size, math.nextafter(-math.pi, 0.0))
    return size


def vector_and_angle(q: Sequence[float]) -> Tuple[P3, float]:
    """A3. The unit axis `(x, y, z)/|(x, y, z)|` and angle (A2) of the rotation `q` stands for;
    `((0, 0, 1), 0.0)` where `|(x, y, z)| <= 1e-290`."""
    axis = (q[0], q[1], q[2])
    if math.hypot(*axis) <= 1e-290:
        return (0.0, 0.0, 1.0), 0.0
    return _unit(axis), rotation_angle(q)


# ----------------------------------------------------------------------------------------
# C. A wire's corners rounded or cut
# ----------------------------------------------------------------------------------------

class CornerOps(Protocol):
    def edges(self) -> List[Any]:
        """The wire's edges in order, each as the wire runs it."""

    def closed(self) -> bool:
        """Whether the wire closes (the last edge ends where the first starts)."""

    def start(self, edge: Any) -> P3: ...
    def end(self, edge: Any) -> P3: ...

    def straight(self, edge: Any) -> bool:
        """Whether the edge is a line segment."""

    def corner(self, a: Any, b: Any, corner: Tuple[P3, P3, P3]) -> Optional[Tuple[P3, Any, P3]]:
        """At the corner between straight edges `a` and `b` given as (the point where they
        meet, the unit direction back along `a`, the unit direction on along `b`): where the
        new edge replacing it starts (on `a`), the new edge, and where it ends (on `b`);
        None where nothing replaces the corner."""

    def curved_corner(self, a: Any, b: Any) -> Optional[Tuple[P3, Any, P3]]:
        """The same at a corner where an edge is curved: raises NotImplementedError where
        the caller gave no way to make one."""

    def kept_straight(self, k: int, p: P3, q: P3) -> Any:
        """The straight edge `k`'s part from `p` to `q` (keeping its own vertices where the
        part ends at them)."""

    def kept_curved(self, edge: Any, p: P3, q: P3) -> Any:
        """The curved edge's part from `p` to `q` (points on it), the way it runs."""

    def assemble(self, edges: List[Any]) -> Any:
        """A wire of the edges in order."""


_AT_POINT = 1e-6      # a wanted point selects a corner this near
_SHORT = 1e-9         # an edge shorter than this is as good as gone
_UNMOVED = 1e-12      # an end moved by no more than this has not moved
_FIT_SLACK = 1e-9     # how far past an edge's far end a cut may lie, as a part of its length
_NO_FIT = "the corners do not fit on the edge between them"

Span = Sequence[P3]   # an edge's start and end points


def _wanted_corners(wanted: List[P3], own: List[Span], joints: int, closed: bool) -> List[int]:
    """The corners the wanted points select, in the order to replace them, each once."""
    if own and not closed:
        for point in wanted:
            if min(math.dist(point, own[0][0]), math.dist(point, own[-1][1])) <= _AT_POINT:
                raise ValueError("a 2D fillet or chamfer at an end of an open wire")
    # A dict keeps the order in which its keys first came.
    selected: Dict[int, None] = {}
    for point in wanted:
        for k in range(joints):
            if math.dist(point, own[k][1]) <= _AT_POINT:
                selected.setdefault(k)
    return list(selected)


def _heading(now: Span, own: Span) -> Optional[P3]:
    """The unit direction of a straight edge as trimmed by now; its own where too little is
    left to tell; None where it never had one."""
    span = own if math.dist(now[0], now[1]) < _SHORT else now
    if math.dist(span[0], span[1]) == 0.0:
        return None
    return _unit(_minus(span[1], span[0]))


def _fraction(span: Span, point: P3) -> float:
    """How far along the segment the point lies: 0 at its start, 1 at its end."""
    whole = _minus(span[1], span[0])
    return _dot(_minus(point, span[0]), whole) / _dot(whole, whole)


def _runs_backwards(now: Span, own: Span) -> bool:
    if math.dist(own[0], own[1]) == 0.0:
        return False
    return _dot(_minus(now[1], now[0]), _unit(_minus(own[1], own[0]))) < -_SHORT


def _what_is_left(ops: CornerOps, k: int, edge: Any, straight: bool, own: Span,
                  now: Span) -> List[Any]:
    """Edge `k` as it enters the new wire: itself, its part, or nothing."""
    moved = max(math.dist(own[0], now[0]), math.dist(own[1], now[1]))
    if moved <= _UNMOVED:
        return [edge]
    if math.dist(now[0], now[1]) < _SHORT:
        # A curved edge that closes on itself has its ends together while still whole: it is
        # gone only if they moved away from where they were and met elsewhere.
        whole_loop = (not straight and math.dist(own[0], own[1]) < _SHORT
                      and moved < _SHORT)
        if not whole_loop:
            return []
    if straight:
        return [ops.kept_straight(k, now[0], now[1])]
    return [ops.kept_curved(edge, now[0], now[1])]


def round_corners(ops: CornerOps, wanted: Optional[List[P3]]) -> Any:
    """C1. The wire with corners replaced (filleted or chamfered by `ops.corner`): those at
    the points `wanted`, or every corner where `wanted` is None.

    The corners: between each edge and the next (and, on a closed wire, between the last and
    the first). A corner is at the point where its first edge ends; a wanted point selects
    each corner within 1e-6 of it. With `wanted` given:
    - on an open wire, a wanted point within 1e-6 of the wire's start or end is an error
      (`ValueError`, "a 2D fillet or chamfer at an end of an open wire");
    - corners are replaced in the order of the wanted points (for each, its corners in wire
      order), each once.
    With `wanted` None, all corners in wire order.

    Each corner replaced trims its two edges back: its first edge now ends where the new
    edge starts, its second starts where it ends. A corner's straight edges are taken as
    they are by then (trimmed by corners already replaced): the corner point is where the
    first, so trimmed, ends, the directions those of the trimmed edges. Where an edge at the
    corner is curved: with `wanted` None the corner is left; otherwise `ops.curved_corner`.
    A corner for which None is made is left.

    Where corners were wanted (only then), a corner does not fit, and is left, where:
    - either of its edges is (by then) shorter than 1e-9;
    - the new edge starts, along its straight first edge, before that edge's start (beyond
      1e-9 of its length) or at or past its end, or ends, along its straight second edge,
      at or before that edge's start or past its end (beyond 1e-9); curved edges always fit.
    It is an error (`ValueError`, "the corners do not fit on the edge between them") where
    the last corner tried did not fit; and, wanted or not, where any straight edge ends up
    running the other way (its direction against its own, beyond -1e-9 in the dot product).

    The wire made: the edges in order, each followed by the edge replacing the corner after
    it, if any. An edge trimmed to less than 1e-9 is dropped; one whose ends both moved by
    no more than 1e-12 is kept itself; else its part (`kept_straight` by its index, or
    `kept_curved`). Then `ops.assemble`."""
    edges = list(ops.edges())
    count = len(edges)
    closed = ops.closed()
    straight = [ops.straight(edge) for edge in edges]
    own = [(ops.start(edge), ops.end(edge)) for edge in edges]
    now = [list(span) for span in own]
    # Corner k is between edge k and the next, counting round.
    joints = count if closed else max(count - 1, 0)

    if wanted is None:
        order = [k for k in range(joints) if straight[k] and straight[(k + 1) % count]]
    else:
        order = _wanted_corners(wanted, own, joints, closed)

    replacing: Dict[int, Any] = {}
    misfit = False  # whether the last corner tried did not fit
    for k in order:
        a, b = k, (k + 1) % count
        misfit = wanted is not None and any(
            straight[i] and math.dist(now[i][0], now[i][1]) < _SHORT for i in (a, b))
        if misfit:
            continue
        if straight[a] and straight[b]:
            along_a, along_b = _heading(now[a], own[a]), _heading(now[b], own[b])
            if along_a is None or along_b is None:
                continue
            made = ops.corner(edges[a], edges[b], (now[a][1], _times(along_a, -1.0), along_b))
        else:
            made = ops.curved_corner(edges[a], edges[b])
        if made is None:
            continue
        leaves, piece, rejoins = made
        if wanted is not None:
            fits_a = not straight[a] or -_FIT_SLACK <= _fraction(now[a], leaves) < 1.0
            fits_b = not straight[b] or 0.0 < _fraction(now[b], rejoins) <= 1.0 + _FIT_SLACK
            misfit = not (fits_a and fits_b)
            if misfit:
                continue
        now[a][1] = leaves
        now[b][0] = rejoins
        replacing[k] = piece

    if misfit or any(straight[k] and _runs_backwards(now[k], own[k]) for k in range(count)):
        raise ValueError(_NO_FIT)

    result: List[Any] = []
    for k, edge in enumerate(edges):
        result.extend(_what_is_left(ops, k, edge, straight[k], own[k], now[k]))
        if k in replacing:
            result.append(replacing[k])
    return ops.assemble(result)


# ----------------------------------------------------------------------------------------
# D. A wire projected onto a shape
# ----------------------------------------------------------------------------------------

class ProjectionOps(Protocol):
    def box(self, shape: Any) -> Tuple[P3, P3]:
        """The shape's bounding box (lowest and highest corners)."""

    def vertex_points(self, shape: Any) -> List[P3]: ...
    def edges(self, shape: Any) -> List[Any]: ...

    def moved(self, shape: Any, offset: P3) -> Any:
        """A copy moved by `offset`."""

    def extruded(self, shape: Any, vector: P3) -> Any:
        """The surface (or solid) the shape sweeps moved straight along `vector`."""

    def scaled(self, shape: Any, centre: P3, factor: float) -> Any:
        """A copy scaled about `centre`."""

    def ruled(self, a: Any, b: Any) -> Any:
        """The ruled surface between two edges (each as a one-edge wire)."""

    def compound(self, shapes: List[Any]) -> Any: ...

    def distance_to_faces(self, point: P3) -> Optional[float]:
        """The distance from the point to the target shape's faces; None where it has none."""

    def section(self, sweep: Any) -> List[Any]:
        """The edges where `sweep` meets the target shape."""

    def to_wires(self, edges: List[Any]) -> List[Any]:
        """The edges joined into wires."""


def _swept_along(ops: ProjectionOps, wire: Any, target: Any, d: P3) -> Any:
    """The surface the wire sweeps along `d`, from well before both shapes to well past."""
    low_w, high_w = ops.box(wire)
    low_t, high_t = ops.box(target)
    diagonal = math.dist([min(pair) for pair in zip(low_w, low_t)],
                         [max(pair) for pair in zip(high_w, high_t)])
    reach = 2.0 * (1.0 + diagonal)
    return ops.extruded(ops.moved(wire, _times(d, -reach)), _times(d, 2.0 * reach))


def _swept_from(ops: ProjectionOps, wire: Any, target: Any, c: P3) -> Any:
    """The cone over the wire with its tip at `c`, from before the target to past it; None
    where the wire has no edges."""
    edges = ops.edges(wire)
    if not edges:
        return None
    distances = [math.dist(c, point) for point in ops.vertex_points(wire)] or [1.0]
    nearest, widest = min(distances), max(distances)
    low, high = ops.box(target)
    # The box's farthest corner is the farther side on each axis.
    farthest = math.hypot(*(max(abs(lo - x), abs(hi - x)) for lo, hi, x in zip(low, high, c)))
    to_faces = ops.distance_to_faces(c)
    closest = 0.0 if to_faces is None else to_faces

    far = 1.1 * farthest / max(nearest, 1e-9)
    near = max(0.5 * closest / max(widest, 1e-9), 1e-3 * far)
    far = max(far, 1.5 * near)
    return ops.compound([ops.ruled(ops.scaled(edge, c, near), ops.scaled(edge, c, far))
                         for edge in edges])


def projection(ops: ProjectionOps, wire: Any, target: Any, along: Tuple[str, P3]) -> List[Any]:
    """D1. The wires along which `wire`, projected onto `target`, meets it: where the target
    meets the surface the wire sweeps, joined into wires (`ops.to_wires`; an empty list where
    they do not meet).

    `along` is ("direction", unit d) or ("point", c).
    - Along a direction: the wire moved back by `reach·d` and swept by `2·reach·d`, where
      `reach = 2·(1 + the diagonal of the box enclosing both shapes' boxes)`.
    - From a point (conically): for each edge of the wire, the ruled surface between its
      copies scaled about `c` by `near` and `far`, all in one compound. With `nearest` and
      `widest` the least and greatest distance from `c` to the wire's vertices (1 where it
      has none), `farthest` the greatest from `c` to a corner of the target's box, and
      `closest` the distance from `c` to the target's faces (0 where it has none):
      `far = 1.1·farthest / max(nearest, 1e-9)`;
      `near = max(0.5·closest / max(widest, 1e-9), 1e-3·far)`; then `far` raised to
      `1.5·near` at least."""
    kind, value = along
    if kind == "direction":
        sweep = _swept_along(ops, wire, target, value)
    elif kind == "point":
        sweep = _swept_from(ops, wire, target, value)
        if sweep is None:
            return []
    else:
        raise ValueError(f"a projection is along a 'direction' or from a 'point', not {kind!r}")
    met = ops.section(sweep)
    return ops.to_wires(met) if met else []
