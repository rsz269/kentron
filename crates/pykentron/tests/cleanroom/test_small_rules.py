"""A1-A3 and font fallback."""

import math
import unittest

from pykentron._cleanroom import default_x, rotation_angle, vector_and_angle


class Near(unittest.TestCase):
    def assert_near(self, got, expected):
        self.assertEqual(len(got), len(expected))
        for g, e in zip(got, expected):
            self.assertAlmostEqual(g, e, places=14)


class DefaultX(Near):
    def test_axes(self):
        self.assertEqual(default_x((0, 0, 1)), (1, 0, 0))
        self.assertEqual(default_x((0, 0, -1)), (-1, 0, 0))
        self.assertEqual(default_x((1, 0, 0)), (0, 0, 1))
        self.assertEqual(default_x((-1, 0, 0)), (0, 0, -1))
        self.assertEqual(default_x((0, 1, 0)), (0, 0, 1))
        self.assertEqual(default_x((0, -1, 0)), (0, 0, -1))

    def test_each_branch(self):
        r5, r13 = math.sqrt(5), math.sqrt(13)
        cases = [
            ((3, 1, 2), (-2 / r13, 0, 3 / r13)),
            ((2, 1, 3), (3 / r13, 0, -2 / r13)),
            ((1, 3, 2), (0, -2 / r13, 3 / r13)),
            ((1, 2, 3), (0, 3 / r13, -2 / r13)),
            ((2, 1.5, 1), (-1.5 / 2.5, 2 / 2.5, 0)),
            ((1, 2, 0.5), (2 / r5, -1 / r5, 0)),
        ]
        for n, expected in cases:
            with self.subTest(n=n):
                self.assert_near(default_x(n), expected)

    def test_ties(self):
        h = math.sqrt(0.5)
        cases = [
            ((1, 1, 1), (h, 0, -h)),    # all equal: y left out, a > c is false
            ((1, 0, 1), (h, 0, -h)),    # a == c
            ((1, 1, 2), (2, 0, -1)),    # a == b, both smallest: y left out
            ((2, 1, 1), (-1, 0, 2)),    # b == c, both smallest: y left out
            ((1, 2, 1), (0, -1, 2)),    # a == c, both smallest: x left out
            ((0, 1, 1), (0, h, -h)),    # b == c
            ((1, 1, 0), (h, -h, 0)),    # a == b, z smallest
            ((-1, 1, 0), (h, h, 0)),
        ]
        for n, along in cases:
            with self.subTest(n=n):
                length = math.hypot(*along)
                self.assert_near(default_x(n), [x / length for x in along])

    def test_any_length(self):
        for size in (1e-320, 1e-200, 1e200, 1.5e308):
            with self.subTest(size=size):
                self.assertEqual(default_x((0, 0, size)), (1, 0, 0))
        self.assert_near(default_x((1e308, 0, 1.5e308)),
                         (3 / math.sqrt(13), 0, -2 / math.sqrt(13)))

    def test_no_negative_zero(self):
        for x in default_x((0, 0, 1)) + default_x((1, 0, 0)):
            self.assertEqual(math.copysign(1.0, x), 1.0)


class Angle(Near):
    def test_plain(self):
        for angle in (0.1, 1.0, math.pi / 2, 3.0):
            for length in (1.0, 7.0, 1e-200, 1e200):
                q = (0, 0, length * math.sin(angle / 2), length * math.cos(angle / 2))
                with self.subTest(angle=angle, length=length):
                    self.assertAlmostEqual(rotation_angle(q), angle, places=14)

    def test_negative_w(self):
        self.assertAlmostEqual(rotation_angle((0, 0, 1, -1)), -math.pi / 2, places=15)
        # 4 radians round is the same as 2*pi - 4 the other way.
        self.assertAlmostEqual(rotation_angle((math.sin(2), 0, 0, math.cos(2))),
                               4 - 2 * math.pi, places=14)

    def test_half_turn(self):
        self.assertEqual(rotation_angle((0, 1, 0, 0.0)), math.pi)
        self.assertEqual(rotation_angle((0, 1, 0, -0.0)), math.pi)
        just_below = rotation_angle((0, 1, 0, -1e-300))
        self.assertGreater(just_below, -math.pi)
        self.assertAlmostEqual(just_below, -math.pi, places=14)

    def test_no_axis(self):
        self.assertEqual(rotation_angle((0, 0, 0, 2)), 0.0)
        still = rotation_angle((0, 0, 0, -2))
        self.assertEqual(still, 0.0)
        self.assertEqual(math.copysign(1.0, still), 1.0)

    def test_huge(self):
        self.assertAlmostEqual(rotation_angle((1.5e308, 1.5e308, 0, 1.5e308)),
                               2 * math.atan2(math.sqrt(2), 1), places=14)


class VectorAndAngle(Near):
    def test_plain(self):
        axis, angle = vector_and_angle((0, 3, 4, 5))
        self.assert_near(axis, (0, 0.6, 0.8))
        self.assertAlmostEqual(angle, math.pi / 2, places=15)

    def test_negative_w_keeps_the_axis(self):
        axis, angle = vector_and_angle((0, 3, 4, -5))
        self.assert_near(axis, (0, 0.6, 0.8))
        self.assertAlmostEqual(angle, -math.pi / 2, places=15)

    def test_tiny_axes(self):
        none = ((0, 0, 1), 0.0)
        self.assertEqual(vector_and_angle((0, 0, 0, 1)), none)
        self.assertEqual(vector_and_angle((0, 0, 0, -1)), none)
        self.assertEqual(vector_and_angle((1e-290, 0, 0, 1)), none)
        self.assertEqual(vector_and_angle((1e-291, 0, 0, 0)), none)
        axis, angle = vector_and_angle((1e-289, 0, 0, 1))
        self.assertEqual(axis, (1, 0, 0))
        self.assertAlmostEqual(angle / 2e-289, 1.0, places=12)

    def test_huge_axis(self):
        axis, angle = vector_and_angle((1.5e308, 1.5e308, 0, 0))
        self.assert_near(axis, (math.sqrt(0.5), math.sqrt(0.5), 0))
        self.assertEqual(angle, math.pi)


class FontFallback(unittest.TestCase):
    def test_only_missing_characters_ask_for_another_font(self):
        from pykentron._kentron import missing_characters
        from pykentron.fonts import fallback_fonts, font_file

        font = font_file("DejaVu Sans")
        self.assertEqual(missing_characters("Plain text\u200d\ufe0f\n", font), [])
        self.assertEqual(fallback_fonts("Plain text", font), [])
        missing = "\U0010fffd"  # (private use: no font is to have it)
        self.assertEqual(missing_characters("a" + missing + missing, font), [missing])


if __name__ == "__main__":
    unittest.main()
