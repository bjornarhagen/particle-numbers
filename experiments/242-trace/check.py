"""242. Check the angular estimate and synthetic groups independently."""
import argparse
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 80


def rows(key):
    p = HERE/(key+".csv")
    if not p.is_file():
        folder, file = {"ordinal": ("236-ordinal", "constants"),
                        "response": ("230-resonance", "bounds"),
                        "scales": ("232-subsequences", "constants")}[key]
        p = HERE.parent/folder/(file+".csv")
    with p.open(newline="") as stream:
        return list(csv.DictReader(stream))


def table(key, column):
    data = rows(key)
    out = {x[column]: x for x in data}
    assert len(out) == len(data)
    return out


def down(x, base=GRID):
    return Q((base*x)//1, base)


def up(x):
    return -down(-x)


def root(x):
    assert x >= 0
    a = isqrt((x.numerator*GRID**2)//x.denominator)
    assert a*a <= x*GRID**2 < (a+1)**2
    return Q(a, GRID), Q(a+int(a*a != x*GRID**2), GRID)


class Box:
    def __init__(self, left, right=None):
        self.lo = Q(left)
        self.hi = self.lo if right is None else Q(right)
        assert self.lo <= self.hi

    @staticmethod
    def cell(r, a="lower", b="upper"):
        return Box(r[a], r[b])

    def rounded(self):
        return Box(down(self.lo), up(self.hi))

    def match(self, row, a="lower", b="upper"):
        assert (down(self.lo), up(self.hi)) == (Q(row[a]), Q(row[b])), row

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        combo = [i*j for i in (self.lo, self.hi) for j in (y.lo, y.hi)]
        return Box(min(combo), max(combo))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        assert y.lo*y.hi > 0
        return self * Box(1/y.hi, 1/y.lo)

    def __abs__(self):
        return Box(max(self.lo, -self.hi, 0), max(self.hi, -self.lo))

    def square(self):
        x = abs(self)
        return Box(x.lo*x.lo, x.hi*x.hi)

    def sqrt(self):
        return Box(root(self.lo)[0], root(self.hi)[1])

    def mid(self):
        return (self.lo+self.hi)/2

    def intersects(self, other):
        return max(self.lo, other.lo) <= min(self.hi, other.hi)


PI = Box(Q(314159265358979323846, 10**20), Q(314159265358979323847, 10**20))
COT = Q(3, 8)
A = Q(9, 4)
SEEDS = [Q(v) for v in ("-3", "-1", "-1/4", "0", "1/2", "1", "7/3")]


def model(seed):
    # Rotate a vector by multiplying by 3/8+i. No angle extraction needed.
    x, y = seed, Q(1)
    t = []
    for j in range(4):
        t.append(x/y)
        if j < 3:
            x, y = COT*x-y, x+COT*y
    assert len(set(t)) == 4
    # (seed+i)^2 (3/8+i)^3, divided by a factor that includes 1/sin(alpha)
    scale = (1+seed**2)*(1+COT*COT)**2
    bias = -2*(x+seed*y)/scale
    ccos = COT*(seed*x-y)/scale
    part = Q(1)/(1+COT*COT)
    gradient = [Q(0)]*4
    for i, j, sign in ((0, 1, 1), (2, 3, 1), (0, 2, -1), (1, 3, -1)):
        gradient[i] += sign/(t[i]-t[j])
        gradient[j] -= sign/(t[i]-t[j])
    p = 4*part-3
    sin2 = 2*COT*part
    assert [w*(1+v*v)*sin2 for w, v in zip(gradient, t)] == [1, p, -p, -1]
    assert sum(abs(x) for x in gradient)*sin2 == 2*(2*part-1+ccos)
    assert bias == sum(-j*w*t[j] for j, w in enumerate(gradient))
    moments = [sum(w*x**i for w, x in zip(gradient, t)) for i in range(4)]
    assert moments[:3] == [0, 0, 0]
    assert moments[3] == (t[3]-t[0])*(t[2]-t[1]) != 0
    r = (t[1]-t[0])/(t[2]-t[0])*(t[3]-t[2])/(t[3]-t[1])
    assert r == Q(73, 36)
    return t, gradient, r


def trial(n, seed, index, row):
    t, grad, r = model(seed)
    if index == 0 or index == 17:
        err = [0]*4
        expected = "zero" if index == 0 else "cubic"
    else:
        err = [5 if (index-1) & (8 >> i) else -5 for i in range(4)]
        expected = "noise"
    assert [int(row[f"e{i}"]) for i in range(4)] == err and row["kind"] == expected
    correction = [2+err[i]-3*x*x+(32*x**3 if index == 17 else 0) for i, x in enumerate(t)]
    pred = sum(grad[i]*(k/A-i*t[i]) for i, k in enumerate(correction))
    assert pred == Q(row["prediction"])

    # Remove common offset 1/3, multiply each difference by N/a.
    a, b, c, d = [n*(t[i]+k/(A*(n+i)))/(n+i) for i, k in enumerate(correction)]
    if a == c or b == d:
        assert all(not row[k] for k in ("ratio", "change", "discrepancy", "lower", "upper"))
        return None, None
    obs = ((b-a)/(c-a))*((d-c)/(d-b))
    change = n*(obs-r)/r
    gap = abs(change-pred)
    assert (obs, change, gap) == tuple(Q(row[k]) for k in ("ratio", "change", "discrepancy"))
    if obs <= Q(1, 4):
        assert row["lower"] == row["upper"] == ""
        return gap, None

    def slope(v):
        return Box(n*abs(obs-r))/(2*PI*v*Box(4*v-1).sqrt())
    angular = Box(slope(max(r, obs)).lo, slope(min(r, obs)).hi)
    angular.match(row)
    return gap, angular


def verify(details):
    notes = table("constants", "item")
    checks = table("controls", "test")
    failed = []
    def source(name, *keys):
        data = table(name, "item")
        return [Box.cell(data[k]) for k in keys]
    def score(name, margin, weak=False):
        row = checks.pop(name)
        Box(margin).match(row)
        ok = margin >= 0 if weak else margin > 0
        assert int(row["passed"]) == ok
        if not ok:
            failed.append(name)
    def record(name, val):
        val.match(notes.pop(name))
        return val

    S, C, a, distance = source("ordinal", "sine", "cosine", "amplitude", "short_spacing")
    lam, g, D, delta, beta, cost, normal = source(
        "scales", "lambda", "G", "D", "delta", "beta", "C", "Lg")
    b1, b2, i1, i2 = source("response", "b1", "b2", "i1", "i2")
    score("branch", min(lam.lo-Q(387, 1000), Q(388, 1000)-lam.hi, S.lo, C.lo, a.lo))
    score("spacing", distance.lo-Q(1, 20))
    score("gradient", (1-4*C.square()).lo)
    for eta in (0, 1, 5, 6):
        cterm = eta*(1-2*C.square())/(a*C*S)
        variable = (4*S.square()+(Box(eta)/(a*S)).square()).sqrt()
        w = record(f"W_{eta}", C*(cterm+variable)/(2*S*PI))
        if eta == 1:
            score("one", Q(1, 5)-w.hi)
        if eta == 5:
            score("five", Q(49, 100)-w.hi)
            score("safe", Q(1, 2)-w.hi)
        if eta == 6:
            score("six", w.hi-Q(1, 2))
    for key, direct, saved in (("G", i1/b1, g), ("delta", (i2-b2*(i1/b1))/b1, delta),
                               ("beta", b2/b1, beta)):
        score(key, min(direct.hi, saved.hi)-max(direct.lo, saved.lo), True)
    c2 = record("quadratic", a*(2*delta*(2-3*normal.square()/cost.square())/D-4*beta))
    score("indeterminate", min(c2.hi, -c2.lo))

    raw = rows("trials")
    tasks = {(int(row["n"]), Q(row["seed"]), int(row["case"])): row for row in raw}
    assert len(tasks) == len(raw) == 252
    for n in (4096, 16777216):
        errors, valid, negative = [], [], []
        for idx in range(18):
            for seed in SEEDS:
                gap, estimate = trial(n, seed, idx, tasks.pop((n, seed, idx)))
                if idx < 17:
                    if gap is not None:
                        errors.append(gap)
                    if estimate is not None:
                        valid.append(estimate.hi)
                elif estimate is not None:
                    negative.append(estimate.lo)
        record(f"regular_open_{n}", Box(119-len(valid)))
        record(f"cubic_open_{n}", Box(7-len(negative)))
        high = max(valid, default=Q(1))
        low = max(negative, default=Q(0))
        diff = max(errors, default=Q(0))
        record(f"discrepancy_{n}", Box(diff))
        record(f"worst_{n}", Box(high))
        record(f"stress_{n}", Box(low))
        if n != 4096:
            score("linear", Q(1, 10)-diff if len(errors) == 119 else -1)
            score("regular", Q(1, 2)-high if len(valid) == 119 else -1)
            score("cubic", low-Q(1, 2))
    assert not notes and not checks and not tasks
    if details:
        print("242 independently checked 252 ratios. Misses:", failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
