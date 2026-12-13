"""Propose centres by rational Newton iteration. Only the independent check is trusted."""
import csv
import json
from fractions import Fraction as Q
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[2] / "results"


def inputs():
    with (RESULTS / "asassn21co_plates.csv").open() as stream:
        plates = [(Q(row["jd"]), Q(row["dB_mag"])) for row in csv.DictReader(stream)
                  if row["used_in_eclipse_fit"] == "1"]
    data = json.loads((RESULTS / "asassn21co.json").read_text(), parse_float=Q)
    return plates, data["plate_sigma_mag"], data["ephemeris"]["epochs"][-2:]


def solve(aug):
    for i, row in enumerate(aug):
        pivot = row[i]
        aug[i] = [v / pivot for v in row]
        for j, other in enumerate(aug):
            if j != i:
                aug[j] = [v - other[i] * a for v, a in zip(other, aug[i])]
    return [row[-1] for row in aug]


def step(x, plates, sigma, modern):
    # Solve Hessian * step = gradient. Bound denominator growth in this
    # untrusted search by rounding each summand on a rational lattice.
    p, epoch, depth, width = x
    aug = [[Q(0)] * 5 for _ in x]
    # Regularise depth towards the export model, with a one-plate scale.
    aug[2][2] = 1 / sigma**2
    aug[2][4] = (depth - Q("0.75")) / sigma**2
    for event in modern:
        n = round((event["mid_jd"] - epoch) / p)
        row = [n, 1, 0, 0, epoch + n*p - event["mid_jd"]]
        for i in range(2):
            for j in range(5):
                aug[i][j] += row[i] * row[j] / event["sigma_d"]**2
    for t, mag in plates:
        n = round((t - epoch) / p)
        q = (t - epoch - n*p) / width
        f = 1 / (1 + q*q)
        df = -2 * q * f*f
        ddf = 2 * (3*q*q - 1) * f**3
        r = depth * f - mag
        dq = [-n / width, -1 / width, Q(0), -q / width]
        g = [depth * df * v for v in dq]
        g[2] = f
        for i, a in enumerate(dq):
            aug[i][4] += round(r*g[i] / sigma**2, 16)
            for j in range(i, 4):
                b = dq[j]
                h = depth * ddf * a * b
                h += df * (a * (j == 2) + b * (i == 2))
                h -= depth * df / width * (a * (j == 3) + b * (i == 3))
                term = round((g[i]*g[j] + r*h) / sigma**2, 16)
                aug[i][j] += term
                if i != j:
                    aug[j][i] += term
    return [round(v - delta, 12) for v, delta in zip(x, solve(aug))]


def report():
    import profile_verify

    data = inputs()
    centers = []
    for divisor in (1, 2):
        x = [Q("4342.5") / divisor, Q(2459290), Q("0.9"), Q(9)]
        for _ in range(5):
            x = step(x, *data)
        centers.append(x)
    return profile_verify.compare(*centers)
