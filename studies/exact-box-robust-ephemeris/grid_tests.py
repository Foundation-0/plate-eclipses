"""Boundary and completeness checks for the independent C contact sweep."""
from fractions import Fraction as Q
import os
import subprocess
import unittest

import grid


class GridTests(unittest.TestCase):
    def setUp(self):
        self.screen = os.environ["SCREEN"]

    def test_entire_domain(self):
        unique, aliases = grid.report(self.screen)
        self.assertEqual(unique["islands_days"], ["(811659/200, 811661/200)"])
        self.assertEqual(aliases["islands_days"],
                         ["[217163/150, 36194/25]", "[217163/50, 108582/25]"])
        for example in (unique, aliases):
            for probe in example["grids_by_steps"].values():
                self.assertEqual(len(probe["bracketing_grid_days"]), len(example["islands_days"]))

    def test_binary64_contacts(self):
        for left in (True, False):
            for right in (True, False):
                result = grid.grid_probe((1, 3), [(Q(1), Q(3), left, right)], 2)
                self.assertEqual(result["hits"], 1 + left + right)

    def test_contact_ties_and_zero_cycle(self):
        a, b, c = Q(10), Q(20), Q(30)

        def sweep(dim, bright):
            return grid.screen_windows(self.screen, 10000, 30000, 0, dim, bright)

        self.assertEqual(sweep([20000, 0], []), [(a, a, True, True), (b, b, True, True)])
        self.assertEqual(sweep([], [20000]), [(a, b, False, False), (b, c, False, True)])
        self.assertEqual(sweep([20000], [20000]), [])
        self.assertEqual(sweep([], [0]), [])
        self.assertEqual(sweep([], []), [(a, c, True, True)])

    def test_reject_instead_of_truncating(self):
        for rows in ("10 30 5 0", "2 10 0 1 999999999 1", "10 30 0 1 1000000001 0",
                     "10 30 0 1 25", "10 30 0 0 extra"):
            result = subprocess.run([self.screen], input=rows, capture_output=True, text=True)
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stdout, "")
            self.assertEqual(result.stderr, "")
