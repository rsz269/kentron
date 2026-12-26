"""A rectangular patch provides an exact reference for each combination of margins."""

import itertools
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from pykentron import Face


class FaceMargins(unittest.TestCase):
    def test_selected_sides_of_placed_face(self):
        face = Face.makePlane(length=6, width=4).translate((10, 20, 30))
        for sides in itertools.product((False, True), repeat=4):
            with self.subTest(sides=sides):
                left, right, bottom, top = sides
                patch = face.extend(1.0, *sides)
                self.assertAlmostEqual(patch.Area(), (4 + left + right) * (6 + bottom + top))
                center = patch.Center()
                self.assertAlmostEqual(center.x, 10 + (right - left) / 2)
                self.assertAlmostEqual(center.y, 20 + (top - bottom) / 2)
                self.assertAlmostEqual(center.z, 30)
        self.assertAlmostEqual(face.extend(0.0).Area(), 24)
        self.assertAlmostEqual(face.Area(), 24)
