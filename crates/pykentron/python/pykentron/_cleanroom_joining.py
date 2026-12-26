"""Joining edges into chains, and a glTF material for a coloured part. Written in a clean room
from requirement cards (2026-12-24)."""

from __future__ import annotations

from collections.abc import Callable, Hashable, Iterable, Sequence
from functools import cache
from heapq import heappop, heappush
from itertools import combinations, pairwise, product
from math import dist, floor
from random import Random

Point = tuple[float, float, float]
End = tuple[Point, Hashable]
Chain = list[tuple[int, bool]]

MODEL_TOLERANCE = 1e-7
CROWDED_CELL = 32
SMALL_PLACE = 64  # ends of a place whose pairs are all worth checking
MOST_LOOKS = 500_000  # pairs of ends that one search for a path may look at
MOST_ATTEMPTS = 100  # attempts of one search for a path
MOST_TRIES = 200  # ends that one end may try in turn as its partner
LARGEST_COORDINATE = 1e150  # its square is still a number
PLASTIC_ROUGHNESS = 0.5


# Ends are numbered: 2 * i is the start of edge (or piece) i, 2 * i + 1 its end. So `end ^ 1` is the other end, `end >> 1` the owner.


def join_edges(ends: Sequence[tuple[End, End]], tolerance: float) -> list[Chain]:
    """Chains of `(edge index, reversed)` that use every edge once and cannot be joined further, in order of their lowest edge index."""
    if not tolerance >= 0:
        raise ValueError(f"tolerance must be zero or more, not {tolerance}")
    points = [point for edge in ends for point, _ in edge]
    keys = [key for edge in ends for _, key in edge]
    reach = max(tolerance, MODEL_TOLERANCE)

    def together(a: int, b: int, within: float = reach) -> bool:
        return (keys[a] is not None and keys[a] == keys[b]) or dist(points[a], points[b]) <= within

    finished: list[Chain] = []
    waiting: list[Chain] = []
    for edge in range(len(ends)):
        (finished if together(2 * edge, 2 * edge + 1, MODEL_TOLERANCE) else waiting).append([(edge, False)])

    as_given = _best_chain([chain[0][0] for chain in waiting], (True, False), together)
    if as_given:
        finished.append(as_given)
        waiting = []
    while waiting:
        outer_ends = [end for chain in waiting for end in (_entry(chain[0]), _exit(chain[-1]))]
        partner = _link_ends([points[end] for end in outer_ends], [keys[end] for end in outer_ends], tolerance)
        if not any(other is not None for other in partner):
            break
        longer = []
        for order, is_ring in _follow_links(waiting, partner):
            chain = _best_chain(order, (is_ring,), together)
            assert chain is not None, "linked edges always have a valid orientation"
            is_closed = len(chain) > 1 and together(_exit(chain[-1]), _entry(chain[0]))
            (finished if is_closed else longer).append(chain)
        waiting = longer
    return sorted(finished + waiting, key=lambda chain: min(edge for edge, _ in chain))


def one_path(ends: Sequence[tuple[End, End]], tolerance: float) -> Chain | None:
    """One chain of `(edge index, reversed)` that uses every edge once, or None if there is none or it cannot tell in reasonable time.

    It may fail to tell only where gaps are uneven: at some place A meets B and B meets C, but A does not meet C.
    It is made to tell where ends that meet are much closer than the edges are long. None is also the answer if a coordinate is not a usable number.
    Raises ValueError for a tolerance that is negative or not a number, and for no other input."""
    if not tolerance >= 0:
        raise ValueError(f"tolerance must be zero or more, not {tolerance}")
    if not ends:
        return []
    points = [point for edge in ends for point, _ in edge]
    keys = [key for edge in ends for _, key in edge]
    if not all(abs(coordinate) < LARGEST_COORDINATE for point in points for coordinate in point):
        return None
    reach = max(tolerance, MODEL_TOLERANCE)

    def together(a: int, b: int) -> bool:
        return (keys[a] is not None and keys[a] == keys[b]) or dist(points[a], points[b]) <= reach

    as_given = _best_chain(list(range(len(ends))), (True, False), together)
    if as_given and not any(turned for _, turned in as_given):
        return as_given

    extent = sum(max(axis) - min(axis) for axis in zip(*points))
    widest = max(min(tolerance, extent), MODEL_TOLERANCE)
    places = cache(lambda radius: _find_places(points, keys, radius))
    for one_way in (True, False):
        if as_given and not one_way:
            return as_given
        if not _may_have_path(places(widest)[0], one_way):
            continue  # a smaller radius only splits places further
        for radius in (MODEL_TOLERANCE, widest):  # coincident ends alone, then all gaps
            place, inexact = places(radius)
            if not _may_have_path(place, one_way):
                continue
            split = _split_places(points, keys, radius, place, inexact, one_way) if inexact else place
            if split:
                return _best_chain(_round_trip(split), (True, False), together)
    return None


def _entry(step: tuple[int, bool]) -> int:
    """The end at which a chain comes into this edge."""
    return 2 * step[0] + step[1]


def _exit(step: tuple[int, bool]) -> int:
    """The end at which a chain leaves this edge."""
    return 2 * step[0] + 1 - step[1]


def _best_chain(order: list[int], ring_choices: Iterable[bool], together: Callable[[int, int], bool]) -> Chain | None:
    """The preferred chain through the edges in this order or its opposite, or None if they do not meet in that order.

    Preferred is one without turned edges, then a closed one, then one in rising index order, then the one with fewest turned edges."""
    if not order:
        return None
    candidates = []
    for is_ring in ring_choices:
        first = order.index(min(order)) if is_ring else 0
        forward = order[first:] + order[:first]
        backward = forward[:1] + forward[:0:-1] if is_ring else forward[::-1]
        for sequence in (forward, backward):
            chain = _fewest_turns(sequence, is_ring, together)
            if chain:
                turns = sum(turned for _, turned in chain)
                is_rising = all(a < b for a, b in pairwise(sequence))
                candidates.append(((turns > 0, not is_ring, not is_rising, turns), chain))
    return min(candidates)[1] if candidates else None


def _fewest_turns(sequence: list[int], is_ring: bool, together: Callable[[int, int], bool]) -> Chain | None:
    """The edges in exactly this sequence with as few as possible turned, or None if they cannot be made to meet."""
    best: tuple[int, Chain] | None = None
    for first_turned in (False, True):
        turns: dict[bool, int] = {first_turned: int(first_turned)}  # fewest turns so far, by whether the latest edge is turned
        came_from: list[dict[bool, bool]] = []
        for previous, edge in pairwise(sequence):
            reached: dict[bool, int] = {}
            source: dict[bool, bool] = {}
            for turned in (False, True):
                options = [(count, was) for was, count in turns.items() if together(_exit((previous, was)), _entry((edge, turned)))]
                if options:
                    count, source[turned] = min(options)
                    reached[turned] = count + turned
            turns = reached
            came_from.append(source)
            if not turns:
                break
        endings = [
            (count, last) for last, count in turns.items()
            if not is_ring or together(_exit((sequence[-1], last)), _entry((sequence[0], first_turned)))
        ]
        if not endings:
            continue
        count, turned = min(endings)
        if best is None or count < best[0]:
            orientation = [turned]
            for source in reversed(came_from):
                orientation.append(source[orientation[-1]])
            best = count, list(zip(sequence, reversed(orientation)))
    return best[1] if best else None


def _follow_links(pieces: list[Chain], partner: list[int | None]) -> list[tuple[list[int], bool]]:
    """The edge indices along each run of linked pieces, and whether the run is a ring."""
    runs = []
    seen: set[int] = set()
    open_ends = [end for end, other in enumerate(partner) if other is None]
    for first in (*open_ends, *range(0, len(partner), 2)):  # what no open end leads to is a ring
        order: list[int] = []
        entered: int | None = first
        while entered is not None and entered >> 1 not in seen:
            seen.add(entered >> 1)
            edges = [edge for edge, _ in pieces[entered >> 1]]
            order += reversed(edges) if entered & 1 else edges
            entered = partner[entered ^ 1]
        if order:
            runs.append((order, partner[first] is not None))
    return runs


def _link_ends(points: list[Point], keys: list[Hashable], tolerance: float) -> list[int | None]:
    """For each end its one partner or None, such that no two partnerless ends of different pieces are together.

    No piece may have ends that coincide with each other."""
    partner: list[int | None] = [None] * len(points)
    _link_coincident(points, keys, partner)
    extent = sum(max(axis) - min(axis) for axis in zip(*points))
    radius = min(tolerance, extent)  # no two ends are further apart than the extent
    if radius > MODEL_TOLERANCE:
        # Short pieces choose first; otherwise their neighbours, being in reach of each other, could link past them.
        short = [end for end in range(len(points)) if dist(points[end], points[end ^ 1]) <= tolerance]
        _link_nearest(points, partner, short, radius)
        _link_nearest(points, partner, list(range(len(points))), radius)
    return partner


def _link_coincident(points: list[Point], keys: list[Hashable], partner: list[int | None]) -> None:
    """Links ends of equal key or within the model tolerance: first each piece to the next one, then end to start, then any."""
    by_key: dict[tuple[int, Hashable], dict[int, None]] = {}
    by_cell: dict[tuple[int, tuple[int, ...]], dict[int, None]] = {}
    homes: list[list[dict[int, None]]] = []  # the groups of free ends that each end is in
    for end, (point, key) in enumerate(zip(points, keys)):
        groups = [by_cell.setdefault((end & 1, _cell(point, MODEL_TOLERANCE)), {})]
        if key is not None:
            groups.append(by_key.setdefault((end & 1, key), {}))
        for group in groups:
            group[end] = None
        homes.append(groups)

    def link(a: int, b: int) -> None:
        partner[a], partner[b] = b, a
        for end in (a, b):
            for group in homes[end]:
                del group[end]

    def free_match(end: int, side: int) -> int | None:
        if keys[end] is not None:
            for other in by_key.get((side, keys[end]), ()):
                if other != end:
                    return other
        for cell in _cells_near(points[end], MODEL_TOLERANCE):
            for other in by_cell.get((side, cell), ()):
                if other != end and dist(points[end], points[other]) <= MODEL_TOLERANCE:
                    return other
        return None

    for end in range(1, len(points) - 1, 2):
        same_key = keys[end] is not None and keys[end] == keys[end + 1]
        if same_key or dist(points[end], points[end + 1]) <= MODEL_TOLERANCE:
            link(end, end + 1)
    for end in range(1, len(points), 2):
        if partner[end] is None and (match := free_match(end, 0)) is not None:
            link(end, match)
    for end in range(len(points)):
        if partner[end] is None and (match := free_match(end, end & 1)) is not None:
            link(end, match)


def _link_nearest(points: list[Point], partner: list[int | None], seekers: list[int], radius: float) -> None:
    """Links free seekers to free ends of other pieces within the radius, the closest pairs first, until no such pair is left."""
    seekers = [end for end in seekers if partner[end] is None]
    if not seekers:
        return
    grid = _free_ends_by_cell(points, partner, radius)
    if radius / 2 > MODEL_TOLERANCE and max(map(len, grid.values())) > CROWDED_CELL:
        _link_nearest(points, partner, seekers, radius / 2)  # thins the crowd, which keeps the number of pairs below small
        grid = _free_ends_by_cell(points, partner, radius)
    pairs = []
    for end in seekers:
        if partner[end] is not None:
            continue
        for cell in _cells_near(points[end], radius):
            for other in grid.get(cell, ()):
                if other >> 1 != end >> 1 and (gap := dist(points[end], points[other])) <= radius:
                    pairs.append((gap, end & 1 == other & 1, min(end, other), max(end, other)))
    for _, _, a, b in sorted(pairs):
        if partner[a] is None and partner[b] is None:
            partner[a], partner[b] = b, a


def _free_ends_by_cell(points: list[Point], partner: list[int | None], radius: float) -> dict[tuple[int, ...], list[int]]:
    """The ends without a partner, grouped by grid cell."""
    grid: dict[tuple[int, ...], list[int]] = {}
    for end, point in enumerate(points):
        if partner[end] is None:
            grid.setdefault(_cell(point, radius), []).append(end)
    return grid


def _cell(point: Point, radius: float) -> tuple[int, ...]:
    """The cell holding the point, in a grid a little coarser than the diameter of a search."""
    return tuple(floor(coordinate / (2.5 * radius)) for coordinate in point)


def _cells_near(point: Point, radius: float) -> Iterable[tuple[int, ...]]:
    """The cells, eight at most, that can hold points within the radius; the reach has a margin for rounding."""
    lows = _cell(tuple(coordinate - 1.001 * radius for coordinate in point), radius)
    highs = _cell(tuple(coordinate + 1.001 * radius for coordinate in point), radius)
    return product(*(range(low, high + 1) for low, high in zip(lows, highs)))


def _root(parent: list[int], item: int) -> int:
    """The representative of the item's group in a forest of parents."""
    while parent[item] != item:
        parent[item] = item = parent[parent[item]]
    return item


def _find_places(points: list[Point], keys: list[Hashable], radius: float) -> tuple[list[int], list[list[int]]]:
    """A place number for each end, equal for ends linked by steps of equal keys or gaps within the radius.

    Also the ends at each place that is not exact; at an exact one, any two ends have equal keys or lie within the radius."""
    parent = list(range(len(points)))
    by_key: dict[Hashable, int] = {}
    clumps: dict[tuple[int, ...], list[int]] = {}  # cells so small that all points in one are within the radius
    clumps_by_cell: dict[tuple[int, ...], dict[tuple[int, ...], None]] = {}
    for end, (point, key) in enumerate(zip(points, keys)):
        small_cell = _cell(point, radius / 5)
        clump = clumps.setdefault(small_cell, [])
        clump.append(end)
        parent[_root(parent, end)] = _root(parent, clump[0])
        if key is not None:
            parent[_root(parent, end)] = _root(parent, by_key.setdefault(key, end))
        clumps_by_cell.setdefault(_cell(point, radius), {})[small_cell] = None
    for point, end in {tuple(point): end for end, point in enumerate(points)}.items():
        for cell in _cells_near(point, radius):
            for small_cell in clumps_by_cell.get(cell, ()):
                clump = clumps[small_cell]
                if _root(parent, clump[0]) != _root(parent, end) and any(dist(point, points[other]) <= radius for other in clump):
                    parent[_root(parent, end)] = _root(parent, clump[0])

    members: dict[int, list[int]] = {}
    for end in range(len(points)):
        members.setdefault(_root(parent, end), []).append(end)
    place = [0] * len(points)
    for number, group in enumerate(members.values()):
        for end in group:
            place[end] = number
    return place, [
        group for group in members.values()
        if not _is_exact([points[end] for end in group], [keys[end] for end in group], radius)
    ]


def _is_exact(points: list[Point], keys: list[Hashable], radius: float) -> bool:
    """Whether any two of the ends have equal keys or lie within the radius; False also for a large group that is hard to tell."""
    if keys[0] is not None and all(key == keys[0] for key in keys):
        return True
    if dist([min(axis) for axis in zip(*points)], [max(axis) for axis in zip(*points)]) <= radius:
        return True
    return len(points) <= SMALL_PLACE and all(
        (keys[a] is not None and keys[a] == keys[b]) or dist(points[a], points[b]) <= radius
        for a in range(len(points)) for b in range(a)
    )


def _odd_places(place: list[int]) -> list[int]:
    """The places where an odd number of ends meet."""
    counts = [0] * (max(place) + 1)
    for number in place:
        counts[number] += 1
    return [number for number, count in enumerate(counts) if count % 2]


def _connected(place: list[int]) -> list[int]:
    """The places as a forest of parents, grouped by which hang together through edges."""
    parent = list(range(max(place) + 1))
    for start, end in zip(place[::2], place[1::2]):
        parent[_root(parent, start)] = _root(parent, end)
    return parent


def _may_have_path(place: list[int], one_way: bool) -> bool:
    """Whether the edges hang together and few enough places have an end to spare; `one_way` is for paths without turned edges.

    For exact places this means that there is a path."""
    parent = _connected(place)
    surplus = [0] * len(parent)
    for start, end in zip(place[::2], place[1::2]):
        surplus[start] += 1
        surplus[end] -= 1
    if any(_root(parent, number) != _root(parent, 0) for number in range(len(parent))):
        return False
    return len(_odd_places(place)) <= 2 and not (one_way and sum(map(abs, surplus)) > 2)


def _round_trip(place: list[int]) -> list[int]:
    """The edges in the order of a path through all of them with as few turned as possible; the places must be exact and allow one."""
    tails, heads = place[::2], place[1::2]
    costs = [1] * len(tails)
    odd = _odd_places(place)
    closing_edge = len(tails)
    if odd:  # an extra edge, free to run either way, closes an open path
        tails.append(odd[1])
        heads.append(odd[0])
        costs.append(0)
    turned = _turn_to_balance(tails, heads, costs)
    leaving: list[list[int]] = [[] for _ in range(max(place) + 1)]
    for edge in reversed(range(len(tails))):
        leaving[heads[edge] if turned[edge] else tails[edge]].append(edge)
    trail: list[tuple[int, int | None]] = [(heads[0] if turned[0] else tails[0], None)]
    trip: list[int] = []
    while trail:
        here, arrived_by = trail[-1]
        if leaving[here]:
            edge = leaving[here].pop()
            trail.append((tails[edge] if turned[edge] else heads[edge], edge))
        else:
            trail.pop()
            if arrived_by is not None:
                trip.append(arrived_by)
    trip.reverse()
    if odd:
        cut = trip.index(closing_edge)
        trip = trip[cut + 1:] + trip[:cut]
    return trip


def _turn_to_balance(tails: list[int], heads: list[int], costs: list[int]) -> list[bool]:
    """The cheapest set of edges to turn so that as many edges leave each place as arrive; an even number must meet at each.

    Turning an edge moves one unit of surplus from its tail to its head, so this is a flow of least cost."""
    count = max(*tails, *heads) + 1
    turned = [False] * len(tails)
    surplus = [0] * count
    touching: list[list[int]] = [[] for _ in range(count)]
    for edge, (tail, head) in enumerate(zip(tails, heads)):
        if tail != head:
            surplus[tail] += 1
            surplus[head] -= 1
            touching[tail].append(edge)
            touching[head].append(edge)
    surplus = [number // 2 for number in surplus]
    potential = [0] * count

    def across(edge: int, here: int) -> tuple[int, int] | None:
        """The place that surplus reaches through the edge, and the cost relative to the potentials; None against the edge."""
        tail, head, cost = (heads[edge], tails[edge], -costs[edge]) if turned[edge] else (tails[edge], heads[edge], costs[edge])
        return (head, cost + potential[tail] - potential[head]) if tail == here else None

    while any(number > 0 for number in surplus):
        distance: dict[int, int] = {}
        queue = [(0, here) for here in range(count) if surplus[here] > 0]
        nearest = 0
        while queue:
            nearest, here = heappop(queue)
            if here in distance:
                continue
            distance[here] = nearest
            if surplus[here] < 0:
                break
            for edge in touching[here]:
                step = across(edge, here)
                if step and step[0] not in distance:
                    heappush(queue, (nearest + step[1], step[0]))
        for here in range(count):
            potential[here] += distance.get(here, nearest)

        untried = [0] * count  # position in `touching` of the first edge not yet found useless in this round
        for source in range(count):
            while surplus[source] > 0:
                here, route, on_route = source, [], {source}
                while surplus[here] >= 0:
                    if untried[here] < len(touching[here]):
                        edge = touching[here][untried[here]]
                        step = across(edge, here)
                        if step and step[1] == 0 and step[0] not in on_route:
                            here = step[0]
                            route.append(edge)
                            on_route.add(here)
                        else:
                            untried[here] += 1
                    elif route:
                        on_route.discard(here)
                        edge = route.pop()
                        here = heads[edge] if turned[edge] else tails[edge]
                        untried[here] += 1
                    else:
                        break
                if surplus[here] >= 0:
                    break
                for edge in route:
                    turned[edge] = not turned[edge]
                surplus[source] -= 1
                surplus[here] += 1
    return turned


def _split_places(
    points: list[Point], keys: list[Hashable], radius: float, place: list[int], inexact: list[list[int]], one_way: bool
) -> list[int] | None:
    """Place numbers with each inexact place split into pairs of ends that meet, such that there is a path; None if none was found.

    Pairs are drawn by chance, always the same for the same input, then exchanged where that joins separate parts."""
    chance = Random(0)
    partner: dict[int, int | None] = {}  # for the ends at inexact places
    is_even = not _odd_places(place)
    looks = 0

    def meets(a: int, b: int) -> bool:
        nonlocal looks
        looks += 1
        if a >> 1 == b >> 1 or (one_way and a & 1 == b & 1):
            return False
        return (keys[a] is not None and keys[a] == keys[b]) or dist(points[a], points[b]) <= radius

    def pair_up(group: list[int]) -> None:
        """Pairs the ends of one place afresh, leaving as few as it can without a partner."""
        free = chance.sample(group, len(group))
        partner.update(dict.fromkeys(group))
        for _ in range(2 * len(group) + 10):
            if len(free) <= len(group) % 2 or looks > MOST_LOOKS:
                break
            end = free.pop()
            match = next((other for other in free[:MOST_TRIES] if meets(end, other)), None)
            if match is None:  # take one that has a partner, which then has to find another
                first = chance.randrange(len(group))
                match = next((other for other in (group[first:] + group[:first])[:MOST_TRIES] if meets(end, other)), None)
            if match is None:
                free.insert(0, end)
                continue
            loser = partner[match]
            if loser is None:
                free.remove(match)
            else:
                partner[loser] = None
                free.insert(0, loser)
            partner[end], partner[match] = match, end

    def exchange(group: list[int], split: list[int], parent: list[int]) -> None:
        """Exchanges partners between two pairs of one place wherever that joins two separate parts."""
        nonlocal looks
        pairs = [(end, partner[end]) for end in group if partner[end] is None or end < partner[end]]
        parts = len({_root(parent, split[end]) for end, _ in pairs})
        has_changed = True
        while has_changed and parts > 1:
            has_changed = False
            may_open = is_even and None not in partner.values()  # a closed path may be opened, once
            for i, j in combinations(range(len(pairs)), 2):
                looks += 1
                if parts == 1 or looks > MOST_LOOKS:
                    break
                (a, b), (c, d) = pairs[i], pairs[j]
                if _root(parent, split[a]) == _root(parent, split[c]) or (b is None and d is None and not meets(a, c)):
                    continue
                choices = [
                    ([pair for pair in new_pairs if None not in pair and not meets(*pair)], new_pairs)
                    for new_pairs in (((a, c), (b, d)), ((a, d), (b, c)))
                ]
                apart, new_pairs = min(choices, key=lambda choice: len(choice[0]))
                if len(apart) > may_open:
                    continue
                changed = [pair for pair in new_pairs if pair not in apart and pair != (None, None)]
                changed += [(end, None) for pair in apart for end in pair]
                changed = [(y, x) if x is None else (x, y) for x, y in changed]
                for end, other in changed:
                    partner[end] = other
                    if other is not None:
                        partner[other] = end
                parent[_root(parent, split[a])] = _root(parent, split[c])
                parts -= 1
                has_changed = True
                pairs[i] = changed[0]
                pairs[j:j + 1] = changed[1:]
                if len(changed) != 2:
                    break

    def split_by_pairs() -> list[int]:
        numbers: dict[int, int] = {}
        split = []
        for end, number in enumerate(place):
            if end in partner:
                other = partner[end]
                number = len(place) + (end if other is None else min(end, other))
            split.append(numbers.setdefault(number, len(numbers)))
        return split

    to_pair = inexact
    for attempt in range(1, MOST_ATTEMPTS + 1):
        for group in to_pair:
            pair_up(group)
        split = split_by_pairs()
        parent = _connected(split)
        for group in inexact:
            exchange(group, split, parent)
        split = split_by_pairs()
        if _may_have_path(split, one_way):
            return split
        looks += 3 * len(points)  # an attempt has a cost of its own
        if looks > MOST_LOOKS:
            break
        parent = _connected(split)
        to_pair = [
            group for group in inexact
            if sum(partner[end] is None for end in group) > len(group) % 2 or len({_root(parent, split[end]) for end in group}) > 1
        ]
        if not to_pair or attempt % 10 == 0:
            to_pair = inexact
    return None


def gltf_material(rgba: Sequence[float], index: int) -> dict[str, object]:
    """The glTF 2.0 material, ready for JSON, of a painted plastic part of this linear colour; `index` is its place in the file."""
    red, green, blue, alpha = (min(max(float(value), 0.0), 1.0) for value in rgba)
    name = f"Plastic {index} #{_display_hex(red)}{_display_hex(green)}{_display_hex(blue)}"
    material: dict[str, object] = {
        "name": name,
        "pbrMetallicRoughness": {
            "baseColorFactor": [red, green, blue, alpha],
            "metallicFactor": 0.0,
            "roughnessFactor": PLASTIC_ROUGHNESS,
        },
        "doubleSided": True,
    }
    if alpha < 1.0:
        material["name"] = f"{name} transparent"
        material["alphaMode"] = "BLEND"
    return material


def _display_hex(linear: float) -> str:
    """A linear colour component as the two sRGB hex digits that colour pickers show."""
    encoded = 12.92 * linear if linear <= 0.0031308 else 1.055 * linear ** (1 / 2.4) - 0.055
    return f"{round(255 * encoded):02X}"
