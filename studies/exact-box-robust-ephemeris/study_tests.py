"""Read the proof against the input rows, independently of elimination order."""
from fractions import Fraction as Q
import unittest

import calibration as cal
import windows as win


class WindowTests(unittest.TestCase):
    def test_boundary_logic(self):
        # A shared epoch must satisfy BOTH dim contacts. A bright label
        # on one of the same contacts destroys the fit, even at the boundary.
        args = ((8, 12), (0, 1), (1, 2), [-11, -9])
        self.assertEqual(win.solve(*args, []), [(Q(10), Q(11), True, True)])
        self.assertEqual(win.solve(*args, [-11]), [])
        self.assertEqual(win.solve((8, 12), (0, 0), (1, 2), [-11, -9], []),
                         [(Q(10), Q(10), True, True)])
        with self.assertRaises(TypeError):
            win.solve((8.0, 12), *args[1:], [])
        with self.assertRaises(ValueError):
            win.solve((1, 2), *args[1:], [])

    def test_partition(self):
        pieces = [(0, 1, True, False), (1, 2, False, True), (2, 3, False, False)]
        self.assertEqual(list(win.complement((0, 3), win.union(pieces))),
                         [(1, 1, True, True), (3, 3, True, True)])
        self.assertEqual(win.union(pieces + [(1, 1, True, True)]), [(0, 3, True, False)])

    def test_comparison_fraction(self):
        plates, epochs = cal.observations()
        proof = win.report(plates, epochs)
        sensitivity = proof["comparison_fraction_sensitivity"]
        self.assertEqual(sensitivity["3/5"]["period_days"], proof["with_both_modern_epochs"])
        self.assertEqual(sensitivity["2/5"]["period_days"], [])
        dim, _ = win.labels(plates, Q(2, 5))
        self.assertIn("bi1569", dim)
        self.assertEqual(win.solve((1000, 45000), (Q("2459286.5"), Q("2459292.5")),
                                   (23, Q("39.6")), dim.values(), []), [])

    def test_affine_witnesses(self):
        plates, epochs = cal.observations()
        proof = win.report(plates, epochs)
        self.assertEqual(proof["dim"], ["b29521", "dsb1716", "dsb1725"])
        self.assertEqual(proof["bright"], 305)
        long, short = proof["cells"]
        self.assertEqual(long["next_mid_jd"], "[307953274207/125000, 307954594207/125000]")
        self.assertEqual(short["period_days"], "(4231669411/1950000, 543031707/250000]")
        for cell in (long, short):
            points = [tuple(map(Q, triple)) for triple in cell["period_epoch_duration"]]
            a, _, b = points
            self.assertTrue(a[0] < points[1][0] < b[0])
            for p, t, d in points:
                self.assertLessEqual(abs(t-Q("2459289.5")), 3)
                self.assertLessEqual(abs(t-cell["cycles_back"][-1]*p-Q("2454944.5")), 5)
                self.assertTrue(23 <= d <= Q("39.6"))
            for row in plates:
                x = Q(row["jd"])
                if row["plate"] in proof["dim"]:
                    k = cell["cycles_back"][proof["dim"].index(row["plate"])]
                    for p, t, d in points:
                        self.assertLessEqual(abs(t-k*p-x), d/2)
                elif (abs(Q(row["dB_mag"])) <= Q(1, 4) and int(row["comparisons_on_plate"]) >= 3
                      and Q(row["comparisons_detected"])/int(row["comparisons_on_plate"]) >= Q(4, 5)):
                    # A single pair of successive cycles brackets this bright
                    # plate at all vertices, hence along both affine segments.
                    k = (a[1]-x)//a[0]
                    for p, t, d in points:
                        gap = min(t-k*p-x, x-t+(k+1)*p) - d/2
                        if p == a[0] and cell is short:  # excluded endpoint
                            self.assertGreaterEqual(gap, 0)
                        else:
                            self.assertGreater(gap, 0)


class CalibrationTests(unittest.TestCase):
    def test_holm_stepdown(self):
        ps = [Q(x, 100) for x in (3, 1, 99, 3, 2)]
        self.assertEqual(cal.holm(ps), [Q(x, 100) for x in (9, 5, 99, 9, 8)])
        self.assertEqual(cal.holm([Q(1, 41)]*31), [Q(31, 41)]*31)
        self.assertEqual(cal.holm([Q(1, 10001)] + [Q(1)]*30)[0], Q(31, 10001))
        self.assertEqual(cal.holm([Q(3, 4)]*2), [Q(1)]*2)
        with self.assertRaises(ValueError):
            cal.holm([Q(-1)])

    def test_paired_budgets(self):
        for i in range(cal.M):
            clean = cal.synthetic(i, 0, False)
            for pct in (0, 10, 25):
                null = cal.synthetic(i, pct, False)
                signal = cal.synthetic(i, pct, True)
                self.assertEqual(sum(x != y for x, y in zip(null, clean)), len(null)*pct//100)
                self.assertEqual([t for t, _, _ in clean], [t for t, _, _ in null])
                self.assertEqual(signal, [(t, v+750*cal.inside(t, cal.TRUE), g)
                                          for t, v, g in null])
                self.assertGreaterEqual(sum(cal.inside(t, cal.TRUE) for t, _, _ in null), 12)
