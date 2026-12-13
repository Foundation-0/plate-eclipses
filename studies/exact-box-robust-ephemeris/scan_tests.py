"""Reference implementation for tiny scans, including the permutation stream."""
from fractions import Fraction as Q
import os
import random
from statistics import mean, median
import subprocess
import unittest


def draws(seed):
    mask = 2**64 - 1
    while True:
        seed = (seed + 0x9E3779B97F4A7C15) & mask
        x = ((seed ^ (seed >> 30)) * 0xBF58476D1CE4E5B9) & mask
        x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & mask
        yield x ^ (x >> 31)


def shuffled(values, groups, stream):
    sample = values.copy()
    for group in sorted(set(groups)):
        ids = [i for i, g in enumerate(groups) if g == group]
        for size in range(len(ids), 1, -1):
            rank = next(stream)
            while rank < 2**64 % size:
                rank = next(stream)
            i, j = ids[rank % size], ids[size - 1]
            sample[i], sample[j] = sample[j], sample[i]
    return sample


def scan(payload):
    return subprocess.run([os.environ["SCAN"]], input=payload, text=True,
                          capture_output=True)


class ScanTests(unittest.TestCase):
    def compare(self, rows, periods, h, minimum, count, seed):
        n = len(rows)
        lines = [f"{n} {len(periods)} {count} {seed} {h} {minimum}"]
        lines.extend(f"{t} {v} {g}" for t, v, g in rows)
        lines.append(" ".join(map(str, periods)))
        proc = scan("\n".join(lines))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        lags, magnitudes, groups = zip(*rows)
        masks = {p: [abs(t - max(1, round(Q(t, p))) * p) <= h for t in lags]
                 for p in periods}

        def peaks(sample):
            scores = {}
            for p, mask in masks.items():
                m = sum(mask)
                if minimum <= m < n:
                    inside = [x for x, hit in zip(sample, mask) if hit]
                    outside = [x for x, hit in zip(sample, mask) if not hit]
                    base = median(sample)

                    def bounded(xs):
                        return mean(Q(min(600, max(-600, x-base))) for x in xs)

                    contrasts = (mean(inside) - mean(outside), median(inside) - base,
                                 bounded(inside) - bounded(outside))
                    scores[p] = [Q(m * (n-m), n) * max(0, d)**2 for d in contrasts]
            return [max(((p, s[i]) for p, s in scores.items()), key=lambda item: item[1])
                    for i in range(3)]

        sample = list(map(Q, magnitudes))
        observed = peaks(sample)
        stream = draws(seed)
        nulls = [peaks(shuffled(sample, groups, stream)) for _ in range(count)]
        self.assertEqual(len(proc.stdout.splitlines()), 3)
        for i, line in enumerate(proc.stdout.splitlines()):
            period, score, exceed = line.split()
            p, expected = observed[i]
            self.assertEqual(int(period), p)
            self.assertAlmostEqual(float(score), float(expected), delta=expected / 10**14)
            self.assertEqual(int(exceed), sum(s[i][1] >= expected for s in nulls))

    def test_random_strata(self):
        rng = random.Random(31337)
        for n in (7, 14, 19, 24, 43):
            rows = [(rng.randrange(500), rng.randrange(-900, 1200), rng.randrange(3))
                    for _ in range(n)]
            self.compare(rows, rng.sample(range(3, 70), 18), 4, 2, 13, rng.getrandbits(64))

    def test_contacts_ties_and_positive_cycles(self):
        self.compare([(0, 90, 0), (9, 7, 0), (21, 7, 1), (31, 7, 1), (55, 1, 0)],
                     [10, 10, 11, 5], 1, 2, 16, 23)
        self.compare([(t, 0, i) for i, t in enumerate((9, 10, 20, 30))],
                     [20, 10], 0, 1, 10, 0)
        self.compare([(10*i, i, 0) for i in range(41)], [10, 20], 0, 1, 9, 100)
        self.compare([(2**64-1, 1000, 0), (1, -1000, 0)], [2**64-1], 0, 1, 0, 2**64-1)

    def test_bad_input(self):
        prefix = "2 1 1 0 0 1 10 7 0 25 -1 0 "
        for payload in ("", str(2**64), "-1", "2 1 1 0 0 1 10 7 2", prefix,
                        prefix+"0", prefix+"3", prefix+"10 junk", prefix+"10.0"):
            with self.subTest(payload=payload):
                proc = scan(payload)
                self.assertEqual(proc.returncode, 1, proc.stderr)
                self.assertTrue(proc.stderr.startswith("scan: "))
