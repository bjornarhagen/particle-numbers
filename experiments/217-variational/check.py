"""Independent verification of the cone, variation estimates and controls."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
ONE = 1 << 64
MASSES = tuple(F(i, 2) for i in range(2, 6))
WEIGHTS = tuple(F(i, 4) for i in range(5))
ORDERS = (F(0), F(1, 2))


def read(name, source=None, alias=None):
    path = HERE/((alias or name)+".csv")
    if not path.exists() and source:
        path = HERE.parent/source/(name+".csv")
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def index(name, keys):
    out = {}
    for r in read(name):
        key = tuple(F(r[k]) for k in keys.split())
        assert key not in out
        out[key] = r
    return out


def interval(name, source, alias=None, **criteria):
    row, = [r for r in read(name, source, alias) if
            all(r[k] == str(v) for k, v in criteria.items())]
    x = F(row["lower"]), F(row["upper"])
    assert x[0] <= x[1]
    return x


def root_test(q, r):
    assert r > 0 and (r*ONE).denominator == 1
    assert (r-F(1, ONE))**2 < q <= r*r


def cone():
    records = index("cone", "mass step")
    growth = dict.fromkeys(MASSES, 1)
    totals = {m: [F(0)]*4 for m in MASSES}
    j = 0
    for step in read("steps", "156-persist"):
        if int(step["id"]) != 2:
            continue
        j += 1
        assert int(step["step"]) == j
        scale = 1 << 160
        hi = int(step["upper"])
        lo = int(step["lower"])
        assert 0 <= lo <= hi <= 36*scale
        for m in MASSES:
            row = records.pop((m, j))
            r, x, y, lam, g = (F(row[k]) for k in ("radius", "value", "operator", "rate", "growth"))
            assert 64*r*scale == 64*hi+scale
            root_test(r, x/4)
            assert y == max(68, 192*r-68)/64
            shifted = max(69+64*(m*m-F(lo, scale)), 192*r-68-64*m*m)
            assert 128*m*lam == max(0, shifted-32*m)
            assert lam < 128
            den = (128-lam)**4
            value = (128+lam)**4*growth[m]
            assert (ONE*g).denominator == 1
            assert (g-F(1, ONE))*den < value <= g*den
            growth[m] = g
            a = g*x/m
            b = g*y/m
            for i, val in enumerate([a*a, 2*a*b, b*b, g*g]):
                totals[m][i] += val
        if j == 78:
            break
    assert j == 78 and not records
    return totals


def integrals():
    out = {}
    for n in (1, 16):
        samples = [r for r in read("quadrature", "199-imaginary") if int(r["freq"]) == 4
                   and int(r["slabs"]) == n]
        assert sorted(int(r["step"]) for r in samples) == list(range(1, 79))
        out[n] = 4*max(sum(sign*F(r["spatial"])+F(r["spatial_error"]) for r in samples)
                       for sign in (-1, 1))
    return out


def trial(a, b, det, sigma):
    w = F(1, 2) if not sigma else F(71, 100)
    assert w*w >= (F(1, 4) if not sigma else F(1, 2))
    n = max(w*x*x+y*y for x, y in product(a, b))
    guess = isqrt(int(n*ONE**2))
    q = F(guess+(guess*guess != n*ONE**2), ONE)
    root_test(n, q)
    return min(det)/q


def bounds(details):
    terms = cone()
    z = integrals()
    k, s = [interval("nodes", "183-slips", test=t) for t in ("curvature", "slope")]
    p = interval("bounds", "209-curvature", "curvature_bounds", quantity="P", pieces=8, edges=2)
    d = interval("constants", "196-cap", item="d")
    n = [(2*y*w-4*x)/r for x, y, w, r in product(k, p, s, d)]
    assert max(k) < 0 and max(p) < 0 and min(s) > 0 and min(d) > 0 and min(n) > 0
    det = interval("controls", "199-imaginary", "tangent_controls", slabs=16, moving=1)
    assert min(det) > 0
    a, b = [interval("slopes", "199-imaginary", slabs=16, moving=1, test="B", freq=i)
            for i in (0, 4)]
    out = index("bounds", "slabs mass theta sigma")
    lowers, uppers = {}, {}
    for slabs, m, weight, sigma in product(z, MASSES, WEIGHTS, ORDERS):
        record = out.pop((slabs, m, weight, sigma))
        assert F(record["Z"]) == z[slabs]
        radius = trial(a, b, det, sigma)
        u, v, w, t = terms[m]
        x = max(abs(z[slabs]*weight/r) for r in k)
        y = max(abs(z[slabs]*(1-weight)/r) for r in s)
        cap = F(record["S_upper"])
        root_test((u+v*x+w*x*x+t*y*y)*F(11, 14), cap)
        assert F(record["S_lower"]) == radius <= cap
        assert (F(record["numerator_low"]), F(record["numerator_high"])) == (min(n), max(n))
        low, high = min(n)/cap, max(n)/radius
        assert (F(record["cost_low"]), F(record["cost_high"])) == (low, high)
        key = slabs, m, weight
        assert lowers.setdefault(key, low) == low and uppers.setdefault(sigma, high) == high
    assert not out
    if details:
        best = max(lowers, key=lowers.get)
        print("217 strongest lower", float(lowers[best]), best,
              "upper", {str(k): float(v) for k, v in uppers.items()})
    return lowers, uppers


def verify(details):
    below, above = bounds(details)
    checks = {}
    for row in read("controls"):
        key = row["test"], F(row["index"])
        assert key not in checks
        checks[key] = row

    def test(key, i, x, y, more):
        r = checks.pop((key, i))
        assert (F(r["x"]), F(r["y"])) == (x, y)
        assert int(r["predict_gt"]) == more and int(r["observed_gt"]) == (x > y)
        ok = x > y if more else y > x
        assert int(r["passed"]) == ok
        if details and not ok:
            print("217 missed", key, i, float(x), float(y))

    m = F(3, 2)
    center = below[16, m, F(1, 2)]
    for n, indices in [(16, [0, 2, 4]), (1, [2])]:
        for j in indices:
            test("threshold_"+str(n), j, below[n, m, F(j, 4)], F(23, 50000), n == 16 and j == 2)
    for w in (0, 1):
        test("endpoint", 4*w, center, below[16, m, w], True)
    test("best", 0, max(below.values()), center, True)
    for order, limit in zip(ORDERS, (471, 486), strict=True):
        test("ceiling", order, above[order], F(limit, 100), False)
    for j in range(1, 21):
        h = 2**j
        limit = F(34, 15)
        diff = limit*F(3*h**3, 3*h**3+8)
        remainder = F(6*h**2, 15*h**3+40)
        test("limit", j, diff, limit, False)
        test("curvature", j, diff, F(11, 12), True)
        test("fixed", j, diff, F(1, h), True)
        test("local", j, remainder, F(1, h), False)
    assert not checks
    print("217 cone flux estimates and threshold comparisons verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
