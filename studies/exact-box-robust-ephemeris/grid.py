"""Controlled synthetic counterexamples. All lags are relative to a fixed epoch."""
from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
import subprocess

import windows


TICKS = 1000  # per day


def cases():
    # Opposite edges of the ninth eclipse, with two tighter bright vetoes.
    p, h = 4_058_300, 11_500
    yield (3_000_000, 45_000_000, p, h,
           [p, 9*p - h + 90, 9*p + h - 90],
           [5*p + 500_000, 9*p - h - 45, 9*p + h + 45])

    # A bright plate halfway between eclipses blocks even divisors.
    p, h = 4_343_270, 19_800
    yield (1_000_000, 45_000_000, p, h,
           [p, 8*p - h + 80, 8*p + h - 80],
           [7*p//2, 36_525_000])


def screen_windows(screen, lo, hi, h, dim, bright):
    rows = [f"{lo} {hi} {h} {len(dim) + len(bright)}"]
    rows.extend(f"{lag} 1" for lag in dim)
    rows.extend(f"{lag} 0" for lag in bright)
    output = subprocess.run([screen], input="\n".join(rows), text=True,
                            stdout=subprocess.PIPE, check=True).stdout
    return [(Q(a)/TICKS, Q(b)/TICKS, left == "1", right == "1")
            for a, left, b, right in (row.split() for row in output.splitlines())]


def grid_probe(bounds, islands, steps):
    """Binary64 uniform grid, testing membership against exact endpoints."""
    lo, hi = map(float, bounds)
    step = (hi - lo) / steps
    grid = [lo + i * step for i in range(steps + 1)]
    hits = 0
    gaps = []
    for a, b, left, right in islands:
        begin = (bisect_left if left else bisect_right)(grid, a)
        end = (bisect_right if right else bisect_left)(grid, b)
        hits += end - begin
        if begin == end and 0 < begin < len(grid):
            gaps.append([str(grid[begin-1]), str(grid[begin])])
    return {"hits": hits, "bracketing_grid_days": gaps}


def report(screen):
    def times(lags):
        return [-Q(t, TICKS) for t in lags]

    records = []
    for lo, hi, p, h, dim, bright in cases():
        bounds = Q(lo, TICKS), Q(hi, TICKS)
        islands = windows.solve(bounds, (Q(0),)*2, (Q(2*h, TICKS),)*2,
                                times(dim), times(bright))
        if islands != screen_windows(screen, lo, hi, h, dim, bright):
            raise ValueError("C and Python disagree on compatible periods")
        if not any(a < Q(p, TICKS) < b for a, b, _, _ in islands):
            raise ValueError("lost the planted period")
        probes = {str(n): grid_probe(bounds, islands, n) for n in (10000, 50000, 100000)}
        if any(probe["hits"] for probe in probes.values()):
            raise ValueError("grid hit a compatible period")
        records.append({
            "planted_days": str(Q(p, TICKS)), "domain_days": list(map(str, bounds)),
            "duration_days": str(Q(2*h, TICKS)),
            "dim_lags_days": [str(Q(t, TICKS)) for t in dim],
            "bright_lags_days": [str(Q(t, TICKS)) for t in bright],
            "islands_days": list(map(windows.notation, islands)),
            "grids_by_steps": probes,
        })
    return records
