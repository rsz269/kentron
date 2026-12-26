import json
import random
from functools import cache
from itertools import combinations, pairwise
from math import dist, inf
from time import perf_counter

import pytest

from pykentron._cleanroom_joining import gltf_material, join_edges, one_path


def line(*stops, keys=None):
    """One edge per pair of x values or points."""
    points = [stop if isinstance(stop, tuple) else (float(stop), 0.0, 0.0) for stop in stops]
    names = keys or [None] * len(points)
    return list(pairwise(zip(points, names)))


def edge(start, end, start_key=None, end_key=None):
    return line(start, end, keys=[start_key, end_key])[0]


def is_together(a, b, within):
    return (a[1] is not None and a[1] == b[1]) or dist(a[0], b[0]) <= max(within, 1e-7)


def assert_sound(ends, tolerance, chains):
    """Checks every promise of the card that holds for any input, by brute force."""
    assert sorted(index for chain in chains for index, _ in chain) == list(range(len(ends)))
    open_chains = []
    for chain in chains:
        runs = [ends[index][::-1] if turned else ends[index] for index, turned in chain]
        for before, after in pairwise(runs):
            assert is_together(before[1], after[0], tolerance)
        if len(chain) > 1:
            assert not any(is_together(*ends[index], 0.0) for index, _ in chain), "a closed edge is a chain of its own"
        if not is_together(runs[0][0], runs[-1][1], tolerance if len(chain) > 1 else 0.0):
            open_chains.append((runs[0][0], runs[-1][1]))
    for first, second in combinations(open_chains, 2):
        assert not any(is_together(a, b, tolerance) for a in first for b in second)


def joined(ends, tolerance=1e-3):
    chains = join_edges(ends, tolerance)
    assert_sound(ends, tolerance, chains)
    return chains


def unturned(*indices):
    return [(index, False) for index in indices]


SQUARE = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 0.0)]


def test_nothing_gives_nothing():
    assert join_edges([], 0.1) == []


@pytest.mark.parametrize("tolerance", [-1.0, float("nan")])
def test_bad_tolerance_is_refused(tolerance):
    with pytest.raises(ValueError):
        join_edges([], tolerance)


def test_path_in_order_stays_in_order():
    assert joined(line(0, 1, 2, 3)) == [unturned(0, 1, 2)]


def test_edges_of_a_shuffled_path_are_not_turned():
    assert joined([edge(2, 3), edge(0, 1), edge(1, 2)]) == [unturned(1, 2, 0)]


def test_path_given_backwards_keeps_the_direction_of_its_edges():
    assert joined([edge(2, 3), edge(1, 2), edge(0, 1)]) == [unturned(2, 1, 0)]


def test_only_the_odd_edge_is_turned():
    assert joined([edge(0, 1), edge(2, 1), edge(2, 3)]) == [[(0, False), (1, True), (2, False)]]


def test_mixed_path_in_order_stays_in_order():
    assert joined([edge(1, 0), edge(2, 1), edge(2, 3)]) == [[(0, True), (1, True), (2, False)]]


def test_square_closes_and_starts_at_its_first_edge():
    assert joined(line(*SQUARE)) == [unturned(0, 1, 2, 3)]


def test_separate_loops_and_paths():
    far_square = [(x + 10.0, y, z) for x, y, z in SQUARE]
    ends = line(*far_square) + line(*SQUARE) + line(20, 21, 22)
    assert joined(ends) == [unturned(0, 1, 2, 3), unturned(4, 5, 6, 7), unturned(8, 9)]


def test_path_through_its_own_start_and_middle_stays_in_order():
    ends = line(0, 1, 0, 2, 3, 2, 4)
    assert joined(ends) == [unturned(0, 1, 2, 3, 4, 5)]
    beside_another = ends + line(50, 51)
    assert joined(beside_another) == [unturned(0, 1, 2, 3, 4, 5), unturned(6)]


def test_equal_keys_join_distant_points():
    assert joined([edge(0, 1, "a", "b"), edge(5, 6, "b", "c")]) == [unturned(0, 1)]


def test_missing_and_different_keys():
    assert len(joined([edge(0, 1), edge(5, 6)])) == 2
    assert len(joined([edge(0, 1, "a", "b"), edge(1, 2, "c", "d")])) == 1


def test_model_tolerance_holds_when_the_given_one_is_smaller():
    assert len(joined([edge(0, 1), edge(1 + 0.5e-7, 2)], 0.0)) == 1
    assert len(joined([edge(0, 1), edge(1 + 3e-7, 2)], 0.0)) == 2


def test_tolerance_bridges_gaps_up_to_its_size():
    assert len(joined([edge(0, 1), edge(1.25, 2)], 0.25)) == 1
    assert len(joined([edge(0, 1), edge(1.26, 2)], 0.25)) == 2


@pytest.mark.parametrize("closed", [edge(1, 1), edge(1, 1.5, "seam", "seam")])
def test_closed_edge_is_finished_alone(closed):
    assert joined([edge(0, 1), closed, edge(1, 2)]) == [unturned(0, 2), unturned(1)]


@pytest.mark.parametrize("order", [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)])
@pytest.mark.parametrize("short", [edge(1, 1.05), edge(0.97, 1.08)])
def test_edge_shorter_than_tolerance_links_its_neighbours(order, short):
    path = [edge(0, 1), short, edge(1.05, 2)]
    expected = [unturned(*(order.index(place) for place in range(3)))]
    assert joined([path[place] for place in order], 0.1) == expected


def test_short_edge_alone_is_open():
    assert joined([edge(0, 0.05)], 0.1) == [unturned(0)]


def test_short_edge_is_not_turned_for_a_smaller_gap():
    assert joined([edge(1.06, 2), edge(0, 1), edge(1.05, 1.01)], 0.1) == [unturned(1, 2, 0)]


def test_random_tangles_are_sound_and_repeatable():
    source = random.Random(7)
    for _ in range(1500):
        spread = source.choice([0.0, 0.05, 0.3])

        def end():
            point = tuple(source.randrange(3) + source.uniform(-spread, spread) for _ in range(3))
            return point, source.choice([None, None, None, 1, 2, 3])

        ends = [(end(), end()) for _ in range(source.randrange(1, 14))]
        tolerance = source.choice([0.0, 0.05, 0.2, 0.6])
        chains = joined(ends, tolerance)
        assert chains == join_edges(ends, tolerance)


def test_shuffled_one_way_loop_is_never_turned():
    source = random.Random(3)
    for _ in range(50):
        ends = [edge(float(i), float((i + 1) % 12)) for i in range(12)]
        source.shuffle(ends)
        (chain,) = joined(ends)
        assert len(chain) == 12 and not any(turned for _, turned in chain)


def big_inputs():
    source = random.Random(5)
    path = line(*range(5001))
    source.shuffle(path)
    gapped = [edge(i + source.uniform(0, 0.04), i + 1 - source.uniform(0, 0.04)) for i in range(5000)]
    source.shuffle(gapped)
    star = [edge((0.0, 0.0, 0.0), (i + 1.0, 1.0, 0.0)) for i in range(5000)]
    cloud = [tuple(((source.random(), source.random(), source.random()), None) for _ in range(2)) for _ in range(3000)]
    return {"path": (path, 1e-3, 1), "gapped": (gapped, 0.1, 1), "star": (star, 1e-3, 2500), "cloud": (cloud, 0.3, None)}


@pytest.mark.parametrize("name", ["path", "gapped", "star", "cloud"])
def test_thousands_of_edges_are_quick(name):
    ends, tolerance, chain_count = big_inputs()[name]
    began = perf_counter()
    chains = join_edges(ends, tolerance)
    assert perf_counter() - began < 1.0
    assert sum(map(len, chains)) == len(ends)
    if chain_count is not None:
        assert len(chains) == chain_count


def path_of(ends, tolerance=1e-3):
    """The answer of `one_path`, checked to be a chain of all edges."""
    chain = one_path(ends, tolerance)
    if chain is not None:
        assert sorted(index for index, _ in chain) == list(range(len(ends)))
        runs = [ends[index][::-1] if turned else ends[index] for index, turned in chain]
        assert all(is_together(before[1], after[0], tolerance) for before, after in pairwise(runs))
    return chain


def turns_in(chain):
    return sum(turned for _, turned in chain)


def fewest_possible_turns(ends, tolerance):
    """By trying every path; infinite if there is none."""
    @cache
    def onward(used, edge, turned):
        if used == 2 ** len(ends) - 1:
            return 0
        here = ends[edge][0 if turned else 1]
        return min((
            flip + onward(used | 1 << other, other, flip)
            for other in range(len(ends)) if not used >> other & 1
            for flip in (0, 1) if is_together(here, ends[other][flip], tolerance)
        ), default=inf)

    return min(flip + onward(1 << edge, edge, flip) for edge in range(len(ends)) for flip in (0, 1))


def walk(source, length, size, jitter=0.0, longest_gap=0.0):
    """Edges of a random walk between neighbouring points of a square grid, each end off by up to the jitter."""
    def near(place):
        return tuple(value + source.uniform(-jitter, jitter) for value in place) + (0.0,)

    place = (size // 2, size // 2)
    ends = []
    for _ in range(length):
        start = near(place)
        while ends and jitter and dist(ends[-1][1][0], start) > longest_gap:
            start = near(place)
        steps = [(place[0] + x, place[1] + y) for x, y in ((1, 0), (-1, 0), (0, 1), (0, -1))]
        place = source.choice([step for step in steps if 0 <= min(step) and max(step) < size])
        ends.append(((start, None), (near(place), None)))
    return ends


def mixed_up(source, ends, turn=True):
    """The edges in another order, and about half of them turned."""
    return [end[::-1] if turn and source.random() < 0.5 else end for end in source.sample(ends, len(ends))]


SQUARE_AND_TAIL = line(*SQUARE) + line(
    (1.0, 1.0, 0.0), (2.0, 1.0, 0.0), (3.0, 1.0, 0.0), (3.0, 0.0, 0.0), (3.0, -1.0, 0.0), (1.0, -1.0, 0.0), (0.0, 0.0, 0.0)
)


def test_path_of_nothing_is_empty():
    assert one_path([], 0.1) == []


def test_path_refuses_a_bad_tolerance():
    with pytest.raises(ValueError):
        one_path([edge(0, 1)], -1.0)


def test_square_and_tail_are_one_path_without_turns():
    source = random.Random(11)
    assert turns_in(path_of(SQUARE_AND_TAIL)) == 0
    for _ in range(30):
        assert turns_in(path_of(mixed_up(source, SQUARE_AND_TAIL, turn=False))) == 0
        ends = mixed_up(source, SQUARE_AND_TAIL)
        chain = path_of(ends)
        assert chain is not None and chain == one_path(ends, 1e-3)


def test_edges_that_are_not_one_path():
    assert path_of([edge(0, 1), edge(5, 6)]) is None
    assert path_of([edge((0.0, 0.0, 0.0), tip) for tip in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (-1.0, 0.0, 0.0))]) is None
    assert path_of(line(*SQUARE) + [edge(8, 8)]) is None


def test_path_goes_through_closed_edges():
    assert path_of([edge(0, 1), edge(1, 1), edge(1, 2)]) == unturned(0, 1, 2)
    assert path_of([edge(1, 2), edge(1, 1), edge(0, 1)]) == unturned(2, 1, 0)


def test_path_order_is_kept_even_with_turned_edges():
    assert path_of(line(0, 1, 0, 2, 3, 2, 4)) == unturned(0, 1, 2, 3, 4, 5)
    assert path_of([edge(1, 0), edge(2, 1), edge(2, 3)]) == [(0, True), (1, True), (2, False)]
    source = random.Random(13)
    for _ in range(200):
        ends = [end[::-1] if source.random() < 0.5 else end for end in walk(source, 9, 3)]
        chain = path_of(ends)
        assert turns_in(chain) == 0 or [index for index, _ in chain] == list(range(9))


def test_path_joins_by_keys_and_tells_equal_places_from_reachable_ones():
    # b meets a by key and c by place, but a and c do not meet each other.
    a, b, c = edge(0, 1, None, "k"), edge(5, 6, "k", None), edge(5, 9)
    assert path_of([a, b]) == unturned(0, 1)
    assert path_of([a, c]) is None
    assert path_of([a, c, b]) is None


def test_small_paths_agree_with_trying_everything():
    source = random.Random(17)
    found = missing = 0
    for _ in range(1500):
        tolerance = source.choice([0.0, 0.1, 0.4])
        if source.random() < 0.5:
            ends = walk(source, source.randrange(1, 7), 3, tolerance * 0.6, tolerance)
        else:
            ends = [
                tuple(((source.randrange(3) + source.uniform(-0.2, 0.2) * (tolerance > 0), 0.0, 0.0), source.choice([None, None, "k"]))
                      for _ in range(2))
                for _ in range(source.randrange(1, 7))
            ]
        ends = mixed_up(source, ends, turn=source.random() < 0.6)
        fewest = fewest_possible_turns(ends, tolerance)
        chain = path_of(ends, tolerance)
        assert chain == one_path(ends, tolerance)
        must_tell = tolerance == 0.0 or all(dist(start[0], end[0]) > tolerance for start, end in ends)
        if must_tell:
            assert (chain is None) == (fewest == inf)
        if chain is None:
            missing += 1
            continue
        found += 1
        if must_tell:
            assert (turns_in(chain) == 0) == (fewest == 0)
        has_keys = any(key for both in ends for _, key in both)
        if tolerance == 0.0 and not has_keys and [index for index, _ in chain] != list(range(len(ends))):
            assert turns_in(chain) == fewest
    assert found > 100 and missing > 100


def test_awkward_input_never_raises():
    source = random.Random(23)
    for tolerance in (0.0, 0.05, 0.3, 5.0, inf):  # short edges, long edges and everything within reach of everything
        for count in (1, 2, 40, 1000):
            cloud = [tuple((tuple(source.random() for _ in range(3)), source.choice([None, None, count, "k"])) for _ in range(2))
                     for _ in range(count)]
            path_of(cloud, tolerance)
    fine = [edge(i * 0.01 + source.uniform(0, 0.002), (i + 1) * 0.01 - source.uniform(0, 0.002)) for i in range(2000)]
    path_of(mixed_up(source, fine), 0.03)
    for value in (float("nan"), inf, -inf, 1e200):
        assert one_path([edge(0, 1), edge(1, value)], 0.1) is None


def big_paths():
    source = random.Random(19)
    petals = [side for i in range(2500) for side in line((0.0, 0.0, 0.0), (i + 1.0, 1.0, 0.0), (0.0, 0.0, 0.0))]
    loose_petals = [
        tuple(((x + source.uniform(-0.04, 0.04), y + source.uniform(-0.04, 0.04), z), key) if x == 0.0 else ((x, y, z), key)
              for (x, y, z), key in side)
        for side in petals
    ]
    far_part = line(*range(1000, 3500))
    return {
        "one way": (mixed_up(source, walk(source, 5000, 40), turn=False), 1e-3, True),
        "either way": (mixed_up(source, walk(source, 5000, 40)), 1e-3, True),
        "plain": (mixed_up(source, line(*range(5001))), 1e-3, True),
        "petals": (mixed_up(source, petals), 1e-3, True),
        "gaps": (mixed_up(source, walk(source, 5000, 40, 0.04, 0.1)), 0.1, True),
        "wide gaps": (mixed_up(source, walk(source, 5000, 40, 0.06, 0.1)), 0.1, True),
        "petals with gaps": (mixed_up(source, loose_petals), 0.1, True),
        "two parts": (mixed_up(source, walk(source, 2500, 40) + far_part), 1e-3, False),
    }


@pytest.mark.parametrize("name", ["one way", "either way", "plain", "petals", "gaps", "wide gaps", "petals with gaps", "two parts"])
def test_thousands_of_edges_make_a_path_quickly(name):
    ends, tolerance, is_path = big_paths()[name]
    began = perf_counter()
    chain = one_path(ends, tolerance)
    assert perf_counter() - began < 1.0
    assert (chain is not None) == is_path
    assert path_of(ends, tolerance) == chain
    if name == "one way":
        assert turns_in(chain) == 0


def test_opaque_material():
    material = gltf_material((0.8, 0.2, 0.0, 1.0), 3)
    surface = material["pbrMetallicRoughness"]
    assert surface["baseColorFactor"] == [0.8, 0.2, 0.0, 1.0]  # the specification's factor is linear too
    assert surface["metallicFactor"] == 0.0  # must be written: the default is 1, bare metal
    assert 0.2 <= surface["roughnessFactor"] <= 0.8
    assert material["doubleSided"] is True
    assert material.get("alphaMode", "OPAQUE") == "OPAQUE"
    assert json.loads(json.dumps(material)) == material


def test_transparent_material_is_blended():
    material = gltf_material((0.0, 0.0, 1.0, 0.25), 0)
    assert material["alphaMode"] == "BLEND"  # by default alpha is ignored
    assert material["pbrMetallicRoughness"]["baseColorFactor"][3] == 0.25


def test_names_show_the_colour_and_differ():
    assert gltf_material((1.0, 0.0, 0.0, 1.0), 0)["name"] == "Plastic 0 #FF0000"
    assert gltf_material((1.0, 0.0, 0.0, 1.0), 1)["name"] == "Plastic 1 #FF0000"
    assert "#BCBCBC" in gltf_material((0.5, 0.5, 0.5, 1.0), 0)["name"]  # linear one half is sRGB 188


def test_rounding_noise_stays_in_the_allowed_range():
    material = gltf_material((1.0000001, -1e-9, 0.5, 1.0000001), 0)
    assert material["pbrMetallicRoughness"]["baseColorFactor"] == [1.0, 0.0, 0.5, 1.0]
    assert "alphaMode" not in material
