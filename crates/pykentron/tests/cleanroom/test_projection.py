"""D1. The mock builds nested tuples that say what was done."""

import unittest

from pykentron._cleanroom import projection


class Ops:
    def __init__(self, boxes, vertices=(), edges=("e", "f"), to_faces=None, met=("s", "t")):
        self.boxes = boxes
        self.vertices = list(vertices)
        self._edges = list(edges)
        self.to_faces = to_faces
        self.met = list(met)
        self.sweeps = []

    def box(self, shape):
        return self.boxes[shape]

    def vertex_points(self, shape):
        assert shape == "wire"
        return self.vertices

    def edges(self, shape):
        assert shape == "wire"
        return self._edges

    def moved(self, shape, offset):
        return ("moved", shape, offset)

    def extruded(self, shape, vector):
        return ("extruded", shape, vector)

    def scaled(self, shape, centre, factor):
        return ("scaled", shape, centre, factor)

    def ruled(self, a, b):
        return ("ruled", a, b)

    def compound(self, shapes):
        return ("compound", shapes)

    def distance_to_faces(self, point):
        return self.to_faces

    def section(self, sweep):
        self.sweeps.append(sweep)
        return self.met

    def to_wires(self, edges):
        assert edges, "to_wires asked to join nothing"
        return [("joined", tuple(edges))]


JOINED = [("joined", ("s", "t"))]


class AlongADirection(unittest.TestCase):
    BOXES = {"wire": ((0.0, 0.0, 0.0), (1.0, 0.5, 0.0)),
             "target": ((0.5, 0.0, 1.0), (1.0, 2.0, 2.0))}

    def test_sweep(self):
        ops = Ops(self.BOXES)
        self.assertEqual(projection(ops, "wire", "target", ("direction", (0.0, 0.0, 1.0))),
                         JOINED)
        # The enclosing box is 1 x 2 x 2: diagonal 3, reach 8.
        self.assertEqual(ops.sweeps, [
            ("extruded", ("moved", "wire", (0.0, 0.0, -8.0)), (0.0, 0.0, 16.0))])

    def test_no_meeting(self):
        ops = Ops(self.BOXES, met=())
        self.assertEqual(projection(ops, "wire", "target", ("direction", (1.0, 0.0, 0.0))), [])


class FromAPoint(unittest.TestCase):
    C = (1.0, 1.0, 1.0)
    # Farthest corner from C: 3 and 4 away along x and y, so 5.
    BOXES = {"target": ((0.0, -3.0, 1.0), (4.0, 2.0, 1.0))}
    # 2 and 4 from C.
    VERTICES = ((1.0, 1.0, 3.0), (1.0, 5.0, 1.0))

    def factors(self, ops):
        self.assertEqual(projection(ops, "wire", "target", ("point", self.C)), JOINED)
        (kind, surfaces), = ops.sweeps
        self.assertEqual(kind, "compound")
        self.assertEqual([s[1][1] for s in surfaces], ["e", "f"])
        found = set()
        for ruled, a, b in surfaces:
            self.assertEqual((ruled, a[0], b[0]), ("ruled", "scaled", "scaled"))
            self.assertEqual((a[1], a[2], b[2]), (b[1], self.C, self.C))
            found.add((a[3], b[3]))
        self.assertEqual(len(found), 1)
        return found.pop()

    def assert_factors(self, ops, near, far):
        got_near, got_far = self.factors(ops)
        self.assertAlmostEqual(got_near / near, 1.0, places=12)
        self.assertAlmostEqual(got_far / far, 1.0, places=12)

    def test_factors(self):
        self.assert_factors(Ops(self.BOXES, self.VERTICES, to_faces=4.0), 0.5, 2.75)

    def test_no_faces_or_touching(self):
        self.assert_factors(Ops(self.BOXES, self.VERTICES, to_faces=None), 2.75e-3, 2.75)
        self.assert_factors(Ops(self.BOXES, self.VERTICES, to_faces=0.0), 2.75e-3, 2.75)

    def test_no_vertices(self):
        self.assert_factors(Ops(self.BOXES, to_faces=4.0), 2.0, 5.5)

    def test_far_is_raised(self):
        self.assert_factors(Ops(self.BOXES, self.VERTICES, to_faces=40.0), 5.0, 7.5)

    def test_vertex_at_the_point(self):
        self.assert_factors(Ops(self.BOXES, [self.C], to_faces=None), 5.5e6, 5.5e9)

    def test_no_meeting(self):
        ops = Ops(self.BOXES, self.VERTICES, met=())
        self.assertEqual(projection(ops, "wire", "target", ("point", self.C)), [])

    def test_no_edges(self):
        ops = Ops(self.BOXES, edges=())
        self.assertEqual(projection(ops, "wire", "target", ("point", self.C)), [])
        self.assertEqual(ops.sweeps, [])


class Otherwise(unittest.TestCase):
    def test_unknown_kind(self):
        with self.assertRaises(ValueError):
            projection(Ops({}), "wire", "target", ("sideways", (0.0, 0.0, 1.0)))

    def test_errors_from_ops_pass(self):
        with self.assertRaises(KeyError):
            projection(Ops({}), "wire", "target", ("direction", (0.0, 0.0, 1.0)))


if __name__ == "__main__":
    unittest.main()
