"""Independent rational certificate checker. No candidate-generator imports."""
import csv
import json
from fractions import Fraction as Q
from pathlib import Path


class Interval:
    """Closed rational intervals. Only divide by strictly positive intervals."""

    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        if self.lo > self.hi:
            raise ValueError("reversed interval")

    def __add__(self, other):
        if not isinstance(other, Interval):
            other = Interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Interval):
            other = Interval(other)
        ends = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(ends), max(ends))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Interval):
            other = Interval(other)
        if other.lo <= 0:
            raise ValueError("positive divisor required")
        return self * Interval(1/other.hi, 1/other.lo)

    def bound(self):
        return max(abs(self.lo), abs(self.hi))

    def hull(self, scale=10**18):
        # Directed rounding controls growth when summing unrelated denominators.
        return Interval(Q(self.lo*scale // 1, scale), Q(-(-self.hi*scale // 1), scale))


def observations():
    root = Path(__file__).resolve().parents[2] / "results"
    with (root / "asassn21co.json").open() as stream:
        data = json.load(stream, parse_float=Q)
    with (root / "asassn21co_plates.csv").open() as stream:
        plates = [(Q(r["jd"]), Q(r["dB_mag"]), data["plate_sigma_mag"])
                  for r in csv.DictReader(stream) if int(r["used_in_eclipse_fit"])]
    epochs = [(e["mid_jd"], None, e["sigma_d"])
              for e in data["ephemeris"]["epochs"] if e["cycle"] in (-1, 0)]
    if len(plates) != data["good_plates"] or len(epochs) != 2:
        raise ValueError("missing observations")
    return plates + epochs


DIM = range(4)
DEPTH_SCALE = Q("0.17")


def equations(x, rows, *, point=False):
    """Enclose penalised half chi-square and its gradient or full Hessian.

    Differentiate N = f D twice, with N=depth*w² and D=w²+u².
    A null magnitude denotes a modern timing constraint.
    """
    p, epoch, depth, w = x
    if min(p.lo, depth.lo, w.lo) <= 0:
        raise ValueError("unphysical parameter range")
    # The scale is the checked-in photometric scatter. This is a penalty,
    # independent of phase, not an extra observation.
    depth_penalty = (depth - Q(3, 4)) / DEPTH_SCALE
    loss = depth_penalty * depth_penalty / 2
    g = [Interval(0)] * 4
    g[2] = depth_penalty / DEPTH_SCALE
    h = [[Interval(0)] * 4 for _ in DIM]
    h[2][2] = Interval(1 / DEPTH_SCALE**2)
    for t, mag, sigma in rows:
        n = round((t - epoch.lo) / p.lo)
        u = t - epoch - n*p
        if 2*u.bound() >= p.lo:
            raise ValueError("cycle ambiguous in box")
        du = [-n, -1, 0, 0]
        if mag is None:
            r, dr = u, du
        else:
            den = w*w + u*u
            f = depth*w*w / den
            r = f - mag
            dn = [0, 0, w*w, 2*depth*w]
            dd = [2*u*du[0], -2*u, 0, 2*w]
            dr = [(dn[i] - f*dd[i]) / den for i in DIM]
        weight = Q(1) / sigma**2
        loss += (r*r*weight/2).hull()
        for i in DIM:
            if point:
                g[i] += (r*dr[i]*weight).hull()
                continue
            for j in range(i, 4):
                d2 = Interval(0)
                if mag is not None:
                    d2n = 2*w if (i, j) == (2, 3) else 0
                    if i == j == 3:
                        d2n = 2*depth
                    d2d = 2*(du[i]*du[j] + (i == j == 3))
                    d2 = (d2n - f*d2d - dr[i]*dd[j] - dr[j]*dd[i]) / den
                h[i][j] += ((dr[i]*dr[j] + r*d2) * weight).hull()
                h[j][i] = h[i][j]
    return loss, g if point else h


def positive_pivots(matrix):
    """Certify SPD by bounding successive Schur complements."""
    pivots = []
    while matrix:
        a = matrix[0][0]
        if a.lo <= 0:
            raise ValueError("Hessian not certified positive definite")
        pivots.append(a.hull(10**9).lo)
        matrix = [[matrix[i][j] - matrix[i][0]*matrix[0][j]/a
                   for j in range(1, len(matrix))] for i in range(1, len(matrix))]
    return pivots


def preconditioner(matrix):
    """Exact inverse of the midpoint Hessian (a positive definite point matrix)."""
    a = [[(v.lo + v.hi)/2 for v in row] + [Q(i == j) for j in DIM]
         for i, row in enumerate(matrix)]
    for col in DIM:
        pivot = a[col][col]
        if not pivot:
            raise ValueError("singular midpoint")
        a[col] = [v / pivot for v in a[col]]
        for i in DIM:
            if i != col:
                a[i] = [v - a[i][col]*u for v, u in zip(a[i], a[col])]
    return [row[4:] for row in a]


def certify(center, radius, rows):
    if len(center) != 4 or radius <= 0 or any(type(v) is not Q for v in [*center, radius]):
        raise ValueError("expected a rational centre and positive radius")
    # The gradient and Hessian must see exactly the same observations.
    rows = tuple(rows)
    for t, mag, sigma in rows:
        if (type(t) not in (int, Q) or type(sigma) not in (int, Q) or sigma <= 0
                or (mag is not None and type(mag) not in (int, Q))):
            raise ValueError("expected rational data and positive scales")
    box = [Interval(v - radius, v + radius) for v in center]
    loss, h = equations(box, rows)
    pivots = positive_pivots(h)
    _, g = equations([Interval(v) for v in center], rows, point=True)
    # Uniform radius r. Bound |Y g(c)| + r ||I - Y H(X)|| row by row.
    bounds = []
    for i, row in enumerate(preconditioner(h)):
        shift = sum(row[k]*g[k] for k in DIM).bound()
        norm = sum((int(i == j) - sum(row[k]*h[k][j] for k in DIM)).bound() for j in DIM)
        bounds.append(Interval(shift + radius*norm).hull().hi)
    if max(bounds) >= radius:
        raise ValueError("Krawczyk image not strictly interior")
    return dict(center=list(map(str, center)), radius=str(radius),
                krawczyk_displacement_upper=list(map(str, bounds)),
                hessian_pivot_lower=list(map(str, pivots)),
                loss=[str(loss.lo), str(loss.hi)])


def sparse_obstruction():
    """Synthetic exact centres and depths. Any positive width fits every P=Δt/k."""
    span, dim = 36525, Q(3, 4)
    rows = [(Q(t), value, Q(1)) for t in (0, span) for value in (None, dim)]
    examples = {}
    for k in (1, 7, 31):
        p = Q(span, k)
        loss, h = equations([Interval(v) for v in (p, 0, dim, 10)], rows)
        positive_pivots([r[:3] for r in h[:3]])
        if loss.bound() or any(v.bound() for v in h[3]):
            raise ValueError("expected exact fit with a null width direction")
        examples[str(k)] = str(p)
    return dict(span_days=span, period_days_by_divisor=examples, hessian_rank=3,
                unidentifiable="width")


def compare(primary, half):
    rows = observations()
    radius = Q(1, 10**7)
    if not (4300 < primary[0] < 4400 and 2150 < half[0] < 2200):
        raise ValueError("unexpected alias family")
    a = certify(primary, radius, rows)
    b = certify(half, radius, rows)
    gap = Q(a["loss"][0]) - Q(b["loss"][1])
    if gap <= 0:
        raise ValueError("shorter alias not strictly separated")
    return dict(parameters=["P_days", "t0_jd", "depth_mag", "width_days"],
                primary=a, half_period=b, primary_minus_half_loss_lower=str(gap),
                synthetic_two_epochs=sparse_obstruction())
