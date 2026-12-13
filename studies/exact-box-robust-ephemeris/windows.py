"""Exact projection of closed dim contacts and strict bright exclusions."""
from fractions import Fraction as Q
from math import ceil, floor


def _eliminate(rows):
    """Fourier–Motzkin elimination of the first variable, retaining strictness."""
    positive = [row for row in rows if row[0] > 0]
    negative = [row for row in rows if row[0] < 0]
    for row in rows:
        if row[0] == 0:
            yield row[1:]
    for a, *u, strict in positive:
        for b, *v, other in negative:
            yield (*[a*y - b*x for x, y in zip(u, v)], strict or other)


def _project(rows, future_cycle=None):
    # Each row is a*t0 + b*h + c*P <= r (or < r if strict), with h = D/2.
    if future_cycle is not None:
        # Substitute t0 = x - mP, then project onto x.
        rows = [(c-future_cycle*a, b, a, r, s) for a, b, c, r, s in rows]
    return _bounds(_eliminate(list(_eliminate(rows))))


def _bounds(rows):
    # Maximise the lower bound, minimise the upper. Strict bounds win ties.
    lower, upper = [], []
    for c, r, strict in rows:
        if not c:
            if r < 0 or (r == 0 and strict):
                return None
        elif c < 0:
            lower.append((r/c, strict))
        else:
            upper.append((r/c, not strict))
    lo, hi = max(lower), min(upper)
    if lo[0] < hi[0] or (lo[0] == hi[0] and not lo[1] and hi[1]):
        return lo[0], hi[0], not lo[1], hi[1]
    return None


def _mid(interval):
    return (interval[0] + interval[1])/2


def witnesses(period, rows):
    """Back substitute at the ends and midpoint. Interpolate on each half.

    At an excluded end only, solve in the closure of this cell. Every strict
    constraint holds at the midpoint and therefore up to the excluded end.
    """
    lo, hi, left, right = period
    points = []
    for p, included in ((lo, left), (_mid(period), True), (hi, right)):
        slice_rows = [(a, b, r-c*p, s and included) for a, b, c, r, s in rows]
        h = _mid(_bounds(_eliminate(slice_rows)))
        t = _mid(_bounds((a, r-b*h, s) for a, b, r, s in slice_rows))
        points.append([str(p), str(t), str(2*h)])
    return points


def union(intervals):
    """Merge touching intervals only when at least one includes the junction."""
    out = []
    for a, b, left, right in sorted(intervals, key=lambda i: (i[0], not i[2])):
        if out:
            x, y, l, r = out[-1]
            if a < y or (a == y and (r or left)):
                end, closed = max((y, r), (b, right))
                out[-1] = (x, end, l, closed)
                continue
        out.append((a, b, left, right))
    return out


def complement(domain, islands):
    lo, end = domain
    left = True
    for a, b, l, r in islands:
        if lo < a or (lo == a and left and not l):
            yield (lo, a, left, not l)
        lo, left = b, not r
    if lo < end or (lo == end and left):
        yield (lo, end, left, True)


def _exact(x):
    if type(x) not in (Q, int):
        raise TypeError("provide exact rational days")
    return Q(x)


def _cycles(window, epoch, time, radius):
    # Any possible contact satisfies t0_lo - t - r <= kP <= t0_hi - t + r.
    start = max(0, ceil((epoch[0] - time - radius) / window[1]))
    end = floor((epoch[1] - time + radius) / window[0])
    return range(start, end+1)


def branches(period, epoch, duration, dim, bright, timings=()):
    """Return (projected P interval, inequalities, dim/timing cycles) per cell.

    Times are at or before the epoch. Optional (time, error) pairs constrain
    other centres to a closed band, with their cycle numbers also unknown.
    """
    p, t, d = (tuple(map(_exact, pair)) for pair in (period, epoch, duration))
    if not (0 < d[0] <= d[1] < p[0] <= p[1] and t[0] <= t[1]):
        raise ValueError("require ordered bounds with 0 < duration < period")
    h = d[1]/2
    required = [(_exact(x), None) for x in dim]
    required.extend((_exact(x), _exact(e)) for x, e in timings)
    bright = list(map(_exact, bright))
    if any(x > t[0] or (e is not None and e < 0) for x, e in required) or any(
            x > t[0] for x in bright):
        raise ValueError("times must be historical and radii nonnegative")

    box = [(1, 0, 0, t[1], False), (-1, 0, 0, -t[0], False),
           (0, 1, 0, h, False), (0, -1, 0, -d[0]/2, False),
           (0, 0, 1, p[1], False), (0, 0, -1, -p[0], False)]
    cells = [((*p, True, True), box, ())]
    for x, e in required:
        refined = []
        for window, rows, cycles in cells:
            for k in _cycles(window, t, x, h if e is None else e):
                # |t0 - kP - x| <= h for dim plates or <= e for timings.
                b = -1 if e is None else 0
                extra = [(s, b, -s*k, s*x + (e or 0), False) for s in (1, -1)]
                interval = _project(rows + extra)
                if interval:
                    refined.append((interval, rows + extra, cycles + (k,)))
        cells = refined
    for window, rows, cycles in cells:
        pieces = [(window, rows)]
        for x in bright:
            if not pieces:
                break
            for k in _cycles(window, t, x, h):
                refined = []
                for _, constraints in pieces:
                    for s in (1, -1):
                        # Either x > t0 - kP + h or x < t0 - kP - h.
                        trial = constraints + [(s, 1, -s*k, s*x, True)]
                        interval = _project(trial)
                        if interval:
                            refined.append((interval, trial))
                pieces = refined
        for interval, constraints in pieces:
            yield interval, constraints, cycles


def solve(period, epoch, duration, dim, bright):
    return union(cell[0] for cell in branches(period, epoch, duration, dim, bright))


def notation(interval):
    a, b, left, right = interval
    return f"{'[' if left else '('}{a}, {b}{']' if right else ')'}"


def labels(plates, fraction):
    reliable = [r for r in plates if int(r["comparisons_on_plate"]) >= 3 and
                int(r["comparisons_detected"]) >= fraction*int(r["comparisons_on_plate"])]
    dim = {r["plate"]: Q(r["jd"]) for r in reliable if Q(r["dB_mag"]) >= Q("0.6")}
    bright = {r["plate"]: Q(r["jd"]) for r in reliable if abs(Q(r["dB_mag"])) <= Q("0.25")}
    return dim, bright


def report(plates, epochs):
    epoch = tuple(epochs[0]["mid_jd"] + s*epochs[0]["sigma_d"] for s in (-1, 1))
    modern = [(epochs[-1]["mid_jd"], epochs[-1]["sigma_d"])]
    domain = (Q(1000), Q(45000))
    core = (Q(23), Q("39.6"))
    dim, bright = labels(plates, Q(4, 5))
    args = (domain, epoch, core, dim.values())
    before = solve(*args, [])
    historical = solve(*args, bright.values())
    cells = list(branches(*args, bright.values(), modern))
    islands = union(cell[0] for cell in cells)
    sensitivity = {}
    for cut in (Q(2, 5), Q(3, 5)):
        faint, normal = labels(plates, cut)
        trial = branches(domain, epoch, core, faint.values(), normal.values(), modern)
        sensitivity[str(cut)] = {
            "dim": list(faint), "bright": len(normal),
            "period_days": list(map(notation, union(i for i, _, _ in trial))),
        }

    # A short, replayable exclusion certificate. Check that three individual
    # bright vetoes already suffice to give the full period projection.
    vetoes = {}
    for name in ("b38867", "dsb764", "dsb920"):
        reduced = solve(*args, [bright[name]])
        vetoes[name] = list(map(notation, reduced))
    if solve(*args, [bright[name] for name in vetoes]) != islands:
        raise ValueError("insufficient bright witnesses")
    return {
        "domain_days": list(map(str, domain)), "epoch_jd": list(map(str, epoch)),
        "duration_days": list(map(str, core)), "dim": list(dim), "bright": len(bright),
        "dim_only_with_2021": list(map(notation, before)),
        "individual_bright_vetoes": vetoes,
        "with_bright_and_2021": list(map(notation, historical)),
        "with_both_modern_epochs": list(map(notation, islands)),
        "comparison_fraction_sensitivity": sensitivity,
        "excluded_days": list(map(notation, complement(domain, islands))),
        "cells": [{"period_days": notation(i), "cycles_back": list(ks),
                   "period_epoch_duration": witnesses(i, rows),
                   "next_mid_jd": notation(_project(rows, 1)),
                   "recurrence_2033_jd": notation(_project(rows, ks[-1]))}
                  for i, rows, ks in cells],
    }
