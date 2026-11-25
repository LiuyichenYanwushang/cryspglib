"""Regression for maximal-hit signatures in the half-open parameter cell."""

from fractions import Fraction
import unittest

from enumerate_parametric_boundaries import closure, witness


class WitnessTests(unittest.TestCase):
    def test_oblique_corner_emits_only_maximal_rank(self):
        box = ((0, 0, 1, 0),)
        diagonal = ((1, 1, 0, 0), (0, 0, 1, 0))
        vertical = ((1, 0, 0, 0), (0, 0, 1, 0))
        events = {diagonal, vertical}
        result = [(p, len(f)-len(box)) for f in closure(events, box)
                  if (p := witness(f, events)) is not None]
        self.assertIsNone(witness(diagonal, events))
        self.assertCountEqual(result, [((Fraction(1, 2), Fraction(1, 2), 0), 0),
                                       ((0, Fraction(1, 2), 0), 1),
                                       ((0, 0, 0), 2)])

    def test_does_not_invent_box_face_events(self):
        diagonal = ((1, 1, 0, 0),)
        point = witness(diagonal, {diagonal})
        self.assertEqual(point, (0, 0, Fraction(1, 2)))


if __name__ == '__main__':
    unittest.main()
