"""Cadence-fixed permutation scans and controlled synthetic defect experiments."""
import csv
import io
import json
import subprocess
from fractions import Fraction as Q
from pathlib import Path
from random import Random
from time import perf_counter

RESULTS = Path(__file__).resolve().parents[2] / "results"
B = 10_000
M = 31
ALPHA = Q(1, 20)
METHODS = ("BLS", "median", "Huber")


def observations():
    with (RESULTS / "asassn21co_plates.csv").open() as stream:
        plates = [r for r in csv.DictReader(stream) if r["used_in_eclipse_fit"] == "1"]
    data = json.loads((RESULTS / "asassn21co.json").read_text(), parse_float=Q)
    targets = {line.split()[0] for line in (RESULTS / "events.txt").read_text().splitlines()
               if line.startswith("J")}
    if len(targets) != M or len(plates) != data["good_plates"]:
        raise ValueError("unexpected family or plate count")
    return plates, {e["cycle"]: e for e in data["ephemeris"]["epochs"]}


def holm(ps):
    """Step-down adjusted p-values in input order, including ties."""
    adjusted = [None] * len(ps)
    bound = Q(0)
    for rank, i in enumerate(sorted(range(len(ps)), key=ps.__getitem__)):
        if type(ps[i]) is not Q or not 0 <= ps[i] <= 1:
            raise ValueError("expected rational probabilities")
        bound = min(Q(1), max(bound, (len(ps) - rank) * ps[i]))
        adjusted[i] = bound
    return adjusted


def scan(exe, rows, periods, seed, halfwidth, minimum):
    lines = [f"{len(rows)} {len(periods)} {B} {seed} {halfwidth} {minimum}"]
    lines.extend(f"{lag} {value} {group}" for lag, value, group in rows)
    lines.extend(map(str, periods))
    result = subprocess.run([exe], input="\n".join(lines), text=True,
                            stdout=subprocess.PIPE, check=True)
    peaks = [(int(p), Q(1 + int(count), B + 1))
             for p, _, count in (line.split() for line in result.stdout.splitlines())]
    if len(peaks) != len(METHODS) or any(p not in periods or not 0 < q <= 1 for p, q in peaks):
        raise ValueError("invalid scan output")
    return peaks


def ticks(days, scale):
    x = days * scale
    if x.denominator != 1:
        raise ValueError("loss of precision")
    return int(x)


def target(exe, plates, epoch):
    groups = {s: i for i, s in enumerate(sorted({r["series"] for r in plates}))}
    unit = 100_000
    rows = [(ticks(epoch - Q(r["jd"]), unit), ticks(Q(r["dB_mag"]), 1000),
             groups[r["series"]]) for r in plates]
    # Adaptive spacing in src/period.py, rounded at each step to the JD tick.
    h, span = ticks(Q("19.8"), unit), max(r[0] for r in rows)
    p, periods = 3000*unit, []
    while p < 45000*unit:
        periods.append(p)
        p += round(Q(h*p, 3*max(p, span)))
    peaks = scan(exe, rows, periods, 1, h, 3)
    out = {"detections": len(rows), "series": len(groups), "trial_periods": len(periods)}
    for method, (period, prob) in zip(METHODS, peaks):
        ids = [r["plate"] for r, (lag, _, _) in zip(plates, rows)
               if abs(lag - max(1, round(Q(lag, period))) * period) <= h]
        # Only this target has checked-in plate photometry. Assign no evidence
        # (p = 1) to each untested member to give a conservative upper bound.
        out[method] = {"first_best_days": str(Q(period, unit)), "inside": ids,
                       "exceedances": int(prob*(B+1))-1, "p": str(prob),
                       "holm_upper": str(holm([prob] + [Q(1)]*(M-1))[0])}
    return out


# Synthetic only. Positive residuals represent dimming. Each pair has identical
# cadence, baseline noise, defects and permutation draws, with or without a dip.
PERIODS = list(range(610, 851, 10))
TRUE, DECOY, HALF = 730, 640, 33


def inside(lag, p):
    return abs(lag - max(1, round(Q(lag, p))) * p) <= HALF


def synthetic(index, percent, inject):
    rng = Random(6200 + index)
    lags = sorted(rng.sample(range(1, 36526), 240))
    values = [rng.randrange(-277, 278) for _ in lags]
    if percent:
        # Concentrate four extreme dimmings on a wrong fold. Sprinkle the
        # remainder uniformly without replacement on the other plates.
        spikes = rng.sample([i for i, t in enumerate(lags) if inside(t, DECOY)], 4)
        others = [i for i in range(len(lags)) if i not in spikes]
        rng.shuffle(others)
        for i in spikes:
            values[i] += 4500
        for i in others[:len(lags)*percent//100 - len(spikes)]:
            values[i] += rng.randrange(800, 1801)
    return [(lag, value + (750 if inject and inside(lag, TRUE) else 0), 0)
            for lag, value in zip(lags, values)]


def cohort(exe, percent, inject, table):
    pairs = [scan(exe, synthetic(i, percent, inject), PERIODS, 7200+i, HALF, 12)
             for i in range(M)]
    report = {}
    for j, method in enumerate(METHODS):
        periods, ps = zip(*(pair[j] for pair in pairs))
        adjusted = holm(ps)
        record = {
            "raw_rejections": sum(p <= ALPHA for p in ps),
            "holm_rejections": sum(p <= ALPHA for p in adjusted),
        }
        for i, (period, p, adj) in enumerate(zip(periods, ps, adjusted)):
            table.writerow([percent, int(inject), i, method, period, int(p*(B+1))-1, p, adj])
        if inject:
            record["recovered"] = periods.count(TRUE)
            record["recovered_and_rejected"] = sum(
                t == TRUE and p <= ALPHA for t, p in zip(periods, adjusted))
        report[method] = record
    return report


def report(exe, plates, epochs):
    output = io.StringIO()
    table = csv.writer(output, lineterminator="\n")
    table.writerow(["defect_percent", "injected", "replicate", "score",
                    "first_best_days", "exceedances", "p", "holm"])
    start = perf_counter()
    observed = target(exe, plates, epochs[0]["mid_jd"])
    split = perf_counter()
    cohorts = {str(pct): {"null": cohort(exe, pct, False, table),
                          "injected": cohort(exe, pct, True, table)}
               for pct in (0, 10, 25)}
    stop = perf_counter()
    print(f"Permutation scans/s including setup: target {B/(split-start):.0f}, "
          f"synthetic {B*M*2*len(cohorts)/(stop-split):.0f}", flush=True)
    return {
        "permutations": B, "family_size": M, "alpha": str(ALPHA),
        "old_holm_floor": str(Q(M, 41)), "holm_floor": str(Q(M, B+1)),
        "ASASSN-21co": observed, "synthetic": cohorts,
    }, output.getvalue()
