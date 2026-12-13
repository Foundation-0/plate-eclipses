"""Tests of the independent verifier, including adversarial candidate boxes."""
from fractions import Fraction as Q
import unittest

import profile_fit
import profile_verify as check


class ProfileTests(unittest.TestCase):
    def test_order(self):
        result = profile_fit.report()
        self.assertGreater(Q(result["primary_minus_half_loss_lower"]), Q(1, 4))
        for key in ("primary", "half_period"):
            box = result[key]
            self.assertGreater(min(map(Q, box["hessian_pivot_lower"])), 0)
            self.assertLess(max(map(Q, box["krawczyk_displacement_upper"])), Q(box["radius"]))

    def test_planted_root_and_false_center(self):
        center = [Q(100), Q(0), Q(3, 4), Q(10)]
        rows = [(Q(t), None, Q(1)) for t in (0, 100)]
        rows.extend([(Q(0), Q(3, 4), Q(1)), (Q(110), Q(3, 8), Q(1))])
        radius = Q(1, 10**7)
        root = check.certify(center, radius, rows)
        self.assertLessEqual(Q(root["loss"][0]), 0)
        self.assertGreaterEqual(Q(root["loss"][1]), 0)
        with self.assertRaisesRegex(ValueError, "Krawczyk"):
            check.certify([center[0] + 10*radius, *center[1:]], radius, rows)
        with self.assertRaisesRegex(ValueError, "Krawczyk"):
            check.certify([center[0] + 10*radius, *center[1:]], radius, iter(rows))
        with self.assertRaisesRegex(ValueError, "rational data"):
            check.certify(center, radius, rows + [(0.0, None, 1)])
        with self.assertRaisesRegex(ValueError, "cycle ambiguous"):
            check.certify(center, radius, rows + [(Q(50), Q(0), Q(1))])

    def test_degeneracy_and_saddle(self):
        self.assertEqual(check.sparse_obstruction()["hessian_rank"], 3)
        rows = [(Q(t), value, Q(1)) for t in (0, 36525) for value in (None, Q(3, 4))]
        with self.assertRaisesRegex(ValueError, "positive definite"):
            check.certify([Q(36525, 7), Q(0), Q(3, 4), Q(10)], Q(1, 10**7), rows)
        # Positive diagonal, indefinite matrix.
        with self.assertRaisesRegex(ValueError, "positive definite"):
            check.positive_pivots([[check.Interval(1), check.Interval(2)],
                                   [check.Interval(2), check.Interval(1)]])

    def test_negative_rounding(self):
        box = check.Interval(-Q(2, 3), Q(1, 3)).hull(10)
        self.assertEqual((box.lo, box.hi), (Q(-7, 10), Q(2, 5)))
        with self.assertRaises(ValueError):
            check.Interval(1) / box
