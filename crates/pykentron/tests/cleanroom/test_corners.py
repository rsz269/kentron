"""C1. Edges are (kind, start, end); the mock cuts each corner back by given lengths."""

import unittest

from pykentron._cleanroom import round_corners

NO_FIT = "the corners do not fit on the edge between them"
AT_END = "a 2D fillet or chamfer at an end of an open wire"


def pt(x, y=0.0):
    return (float(x), float(y), 0.0)


def line(p, q):
    return ("line", p, q)


def arc(p, q):
    return ("arc", p, q)


def path(*points):
    return [line(p, q) for p, q in zip(points, points[1:])]


def shifted(p, d, s):
    return tuple(x + s * y for x, y in zip(p, d))


class Ops:
    def __init__(self, edges, closed=False, back=0.5, on=None, curved=None, skip=()):
        self._edges = edges
        self._closed = closed
        self.back = back
        self.on = back if on is None else on
        self.curved = curved
        self.skip = skip      # points of corners for which nothing is made
        self.tried = []       # (point, back along a, on along b) of each call of corner

    def edges(self):
        return self._edges

    def closed(self):
        return self._closed

    def start(self, e):
        return e[1]

    def end(self, e):
        return e[2]

    def straight(self, e):
        return e[0] == "line"

    def corner(self, a, b, corner):
        self.tried.append(corner)
        p, u, v = corner
        if p in self.skip:
            return None
        return shifted(p, u, self.back), ("new", p), shifted(p, v, self.on)

    def curved_corner(self, a, b):
        if self.curved is None:
            raise NotImplementedError
        return self.curved(a, b)

    def kept_straight(self, k, p, q):
        return ("part", k, p, q)

    def kept_curved(self, e, p, q):
        return ("curved part", e, p, q)

    def assemble(self, edges):
        return edges


SQUARE = [pt(0, 0), pt(2, 0), pt(2, 2), pt(0, 2), pt(0, 0)]
# A short edge (length 1, from (4, 0) to (4, 1)) between long ones.
STEP = [pt(0, 0), pt(4, 0), pt(4, 1), pt(8, 1), pt(8, 5)]


class AllCorners(unittest.TestCase):
    def test_closed(self):
        ops = Ops(path(*SQUARE), closed=True)
        self.assertEqual(round_corners(ops, None), [
            ("part", 0, pt(0.5, 0), pt(1.5, 0)), ("new", pt(2, 0)),
            ("part", 1, pt(2, 0.5), pt(2, 1.5)), ("new", pt(2, 2)),
            ("part", 2, pt(1.5, 2), pt(0.5, 2)), ("new", pt(0, 2)),
            ("part", 3, pt(0, 1.5), pt(0, 0.5)), ("new", pt(0, 0)),
        ])
        self.assertEqual([c[0] for c in ops.tried], SQUARE[1:])
        self.assertEqual(ops.tried[0], (pt(2, 0), pt(-1, 0), pt(0, 1)))

    def test_open(self):
        edges = path(*SQUARE[:4])
        self.assertEqual(round_corners(Ops(edges), None), [
            ("part", 0, pt(0, 0), pt(1.5, 0)), ("new", pt(2, 0)),
            ("part", 1, pt(2, 0.5), pt(2, 1.5)), ("new", pt(2, 2)),
            ("part", 2, pt(1.5, 2), pt(0, 2)),
        ])

    def test_edges_used_up_are_dropped(self):
        self.assertEqual(round_corners(Ops(path(*SQUARE), closed=True, back=1.0), None),
                         [("new", p) for p in SQUARE[1:]])

    def test_overlapping_cuts_are_an_error(self):
        with self.assertRaises(ValueError) as caught:
            round_corners(Ops(path(*SQUARE), closed=True, back=1.5), None)
        self.assertEqual(str(caught.exception), NO_FIT)

    def test_edge_used_up_before_its_second_corner(self):
        with self.assertRaises(ValueError) as caught:
            round_corners(Ops(path(*STEP[:4]), back=1.0), None)
        self.assertEqual(str(caught.exception), NO_FIT)

    def test_nothing_made(self):
        edges = path(*SQUARE[:4])
        self.assertEqual(round_corners(Ops(edges, skip=SQUARE), None), edges)

    def test_unmoved_ends_keep_the_edges(self):
        edges = path(*SQUARE[:3])
        self.assertEqual(round_corners(Ops(edges, back=1e-13), None),
                         [edges[0], ("new", pt(2, 0)), edges[1]])

    def test_curved_corners_are_left(self):
        edges = [line(pt(0), pt(2)), arc(pt(2), pt(4)), line(pt(4), pt(4, 2)),
                 line(pt(4, 2), pt(0, 2))]
        self.assertEqual(round_corners(Ops(edges), None), [
            edges[0], edges[1], ("part", 2, pt(4), pt(4, 1.5)), ("new", pt(4, 2)),
            ("part", 3, pt(3.5, 2), pt(0, 2)),
        ])

    def test_edge_without_a_direction(self):
        edges = [line(pt(0), pt(2)), line(pt(2), pt(2)), line(pt(2), pt(2, 2))]
        self.assertEqual(round_corners(Ops(edges), None), edges)

    def test_circle_empty_and_single(self):
        circle = [arc(pt(1), pt(1))]
        self.assertEqual(round_corners(Ops(circle, closed=True), None), circle)
        self.assertEqual(round_corners(Ops([]), None), [])
        self.assertEqual(round_corners(Ops([], closed=True), None), [])
        single = path(pt(0), pt(1))
        self.assertEqual(round_corners(Ops(single), None), single)


class WantedCorners(unittest.TestCase):
    def assert_no_fit(self, ops, wanted):
        with self.assertRaises(ValueError) as caught:
            round_corners(ops, wanted)
        self.assertEqual(str(caught.exception), NO_FIT)

    def test_one(self):
        edges = path(*SQUARE)
        self.assertEqual(round_corners(Ops(edges, closed=True), [pt(0, 0)]), [
            ("part", 0, pt(0.5, 0), pt(2, 0)), edges[1], edges[2],
            ("part", 3, pt(0, 2), pt(0, 0.5)), ("new", pt(0, 0)),
        ])

    def test_none_selected(self):
        edges = path(*SQUARE)
        for wanted in ([], [pt(1, 1)], [pt(2.000002, 0)]):
            with self.subTest(wanted=wanted):
                self.assertEqual(round_corners(Ops(edges, closed=True), wanted), edges)

    def test_order_and_each_once(self):
        ops = Ops(path(*SQUARE), closed=True)
        near = pt(2, 0.0000005)
        round_corners(ops, [pt(2, 2), pt(2, 0), pt(2, 2), near])
        self.assertEqual([c[0] for c in ops.tried], [pt(2, 2), pt(2, 0)])

    def test_one_point_with_two_corners(self):
        # The wire passes (2, 0) twice.
        edges = path(pt(0), pt(2), pt(2, 2), pt(4, 2), pt(2), pt(2, -2))
        ops = Ops(edges, back=0.25)
        result = round_corners(ops, [pt(2)])
        self.assertEqual([c[0] for c in ops.tried], [pt(2), pt(2)])
        self.assertEqual(result.count(("new", pt(2))), 2)

    def test_end_of_an_open_wire(self):
        for p in (pt(0, 0), pt(8, 5), pt(0, 0.0000005)):
            with self.subTest(p=p):
                ops = Ops(path(*STEP))
                with self.assertRaises(ValueError) as caught:
                    round_corners(ops, [pt(4, 0), p])
                self.assertEqual(str(caught.exception), AT_END)
                self.assertEqual(ops.tried, [])

    def test_does_not_fit_what_is_left(self):
        for wanted in ([STEP[1], STEP[2]], [STEP[2], STEP[1]]):
            with self.subTest(wanted=wanted):
                self.assert_no_fit(Ops(path(*STEP), back=0.75), wanted)

    def test_misfit_before_the_last_is_left(self):
        self.assertEqual(round_corners(Ops(path(*STEP), back=0.75), STEP[1:4]), [
            ("part", 0, pt(0, 0), pt(3.25, 0)), ("new", pt(4, 0)),
            ("part", 1, pt(4, 0.75), pt(4, 1)),
            ("part", 2, pt(4, 1), pt(7.25, 1)), ("new", pt(8, 1)),
            ("part", 3, pt(8, 1.75), pt(8, 5)),
        ])

    def test_edge_already_used_up(self):
        ops = Ops(path(*STEP), back=1.0)
        self.assert_no_fit(ops, STEP[1:3])
        self.assertEqual([c[0] for c in ops.tried], [STEP[1]])
        self.assertEqual(round_corners(Ops(path(*STEP), back=1.0), STEP[1:4]), [
            ("part", 0, pt(0, 0), pt(3, 0)), ("new", pt(4, 0)),
            ("part", 2, pt(4, 1), pt(7, 1)), ("new", pt(8, 1)),
            ("part", 3, pt(8, 2), pt(8, 5)),
        ])

    def test_reaching_the_far_ends_fits(self):
        # Back to the first edge's very start, and on to the second's very end.
        edges = path(pt(0), pt(1), pt(1, 1))
        self.assertEqual(round_corners(Ops(edges, back=1.0), [pt(1)]), [("new", pt(1))])
        # Slightly past, within the slack.
        self.assertEqual(round_corners(Ops(edges, back=1.0 + 5e-10), [pt(1)]),
                         [("new", pt(1))])

    def test_past_the_far_ends(self):
        edges = path(pt(0), pt(1), pt(1, 1))
        self.assert_no_fit(Ops(edges, back=1.0 + 1e-8, on=0.5), [pt(1)])
        self.assert_no_fit(Ops(edges, back=0.5, on=1.0 + 1e-8), [pt(1)])

    def test_no_room_taken(self):
        edges = path(pt(0), pt(1), pt(1, 1))
        self.assert_no_fit(Ops(edges, back=0.0, on=0.5), [pt(1)])
        self.assert_no_fit(Ops(edges, back=0.5, on=0.0), [pt(1)])
        self.assert_no_fit(Ops(edges, back=-0.5, on=0.5), [pt(1)])

    def test_nothing_made_is_not_a_misfit(self):
        ops = Ops(path(*STEP), back=0.75, skip=[STEP[3]])
        self.assertEqual(round_corners(ops, STEP[1:4])[-2:], path(*STEP)[2:])


class CurvedCorners(unittest.TestCase):
    EDGES = [line(pt(0), pt(2)), arc(pt(2), pt(4)), arc(pt(4), pt(6))]

    def test_no_way_to_make_one(self):
        with self.assertRaises(NotImplementedError):
            round_corners(Ops(self.EDGES), [pt(2)])

    def test_made(self):
        calls = []

        def curved(a, b):
            calls.append((a, b))
            return pt(1.5), "blend", pt(2.5, 0.25)

        self.assertEqual(round_corners(Ops(self.EDGES, curved=curved), [pt(2)]), [
            ("part", 0, pt(0), pt(1.5)), "blend",
            ("curved part", self.EDGES[1], pt(2.5, 0.25), pt(4)), self.EDGES[2],
        ])
        self.assertEqual(calls, [(self.EDGES[0], self.EDGES[1])])

    def test_none_made(self):
        self.assertEqual(round_corners(Ops(self.EDGES, curved=lambda a, b: None), [pt(2)]),
                         self.EDGES)

    def test_the_straight_edge_must_still_fit(self):
        ops = Ops(self.EDGES, curved=lambda a, b: (pt(-1), "blend", pt(3)))
        with self.assertRaises(ValueError) as caught:
            round_corners(ops, [pt(2)])
        self.assertEqual(str(caught.exception), NO_FIT)

    def test_curved_edges_always_fit(self):
        ops = Ops(self.EDGES, curved=lambda a, b: (pt(9), "blend", pt(-9)))
        self.assertEqual(round_corners(ops, [pt(4)]), [
            self.EDGES[0], ("curved part", self.EDGES[1], pt(2), pt(9)), "blend",
            ("curved part", self.EDGES[2], pt(-9), pt(6)),
        ])

    def test_loop_of_one_edge(self):
        drop = arc(pt(0), pt(0))
        ops = Ops([drop], closed=True, curved=lambda a, b: (pt(1, -1), "blend", pt(1, 1)))
        self.assertEqual(round_corners(ops, [pt(0)]),
                         [("curved part", drop, pt(1, 1), pt(1, -1)), "blend"])

    def test_loop_barely_trimmed_stays(self):
        drop = arc(pt(0), pt(0))
        p, q = pt(0, -1e-10), pt(0, 1e-10)
        ops = Ops([drop], closed=True, curved=lambda a, b: (p, "blend", q))
        self.assertEqual(round_corners(ops, [pt(0)]), [("curved part", drop, q, p), "blend"])

    def test_curved_edge_used_up_is_dropped(self):
        ops = Ops(self.EDGES, curved=lambda a, b: (pt(1), "blend", pt(4)))
        self.assertEqual(round_corners(ops, [pt(2)]),
                         [("part", 0, pt(0), pt(1)), "blend", self.EDGES[2]])


if __name__ == "__main__":
    unittest.main()
