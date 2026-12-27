"""504. Compare chord-length and derivative inversion at a known ceiling."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
import importlib.util
from math import factorial, isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def direct_solver():
    path = HERE.parent/"499-array"/"array.py"
    if not path.is_file():
        path = HERE/"source499.py"
    spec = importlib.util.spec_from_file_location("wave499_direct", path)
    assert spec is not None and spec.loader is not None
    solver = importlib.util.module_from_spec(spec)
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(solver)
    finally:
        sys.dont_write_bytecode = previous
    return solver


s = direct_solver()


COUNTS = (1, 2, 5, 13, 34, 144, 1597, 10000, 10**6, 10**12, 10**18)
EPS = Q(1, 10**37)
BOUND = Q(".401")
assert BOUND**54/factorial(55) < Q(1, 10**89)


@lru_cache(None)
def sinc(z):
    # Fixed grid, alternating series through z^52. Each recurrence
    # contracts the previous error by at least a factor of six.
    # Flooring z^2 and the product costs at most two units apiece.
    # Thus the sum error is under 100/S besides the tail above.
    assert 0 <= z <= BOUND
    zz = (z*z*s.S)//1
    value = term = s.S
    for j in range(2, 53, 2):
        term = (-term*zz)//(s.S*j*(j+1))
        value += term
    return Q(value, s.S)


@lru_cache(None)
def square(nmax, q):
    # For q<=.4*N+.25 the squared reading is below 10^36,
    # so even 10^-88 sinc error plus 499's square error fits EPS.
    return s.square(q)*sinc(q/nmax)**2


@lru_cache(None)
def measure(nmax, q, bias):
    z = square(nmax, q)
    a = isqrt(z*s.REPORT**2//1)
    assert Q(a, s.REPORT)**2 < z-EPS and z+EPS < Q(a+1, s.REPORT)**2
    return a+bias


@lru_cache(None)
def invert(nmax, report):
    target = Q(report, s.REPORT)**2
    # A short bracket for G. The simpler q*sinc(q/N) differs
    # from G by <=1.045 and has derivative above .91. Find its
    # crossing up to a whole unit and leave two units either side.
    a, b = 0, 2*nmax//5+4
    while b-a > 1:
        mid = (a+b)//2
        if mid*sinc(Q(mid, nmax))*s.REPORT < report:
            a = mid
        else:
            b = mid
    lo = max(150000, (a-2)*s.TURN)
    hi = min(400000*nmax+250000, (b+2)*s.TURN)
    assert square(nmax, Q(lo, s.TURN))+EPS < target < square(nmax, Q(hi, s.TURN))-EPS
    while hi-lo > 1:
        mid = (lo+hi)//2
        z = square(nmax, Q(mid, s.TURN))
        assert abs(z-target) > EPS
        if z < target:
            lo = mid
        else:
            hi = mid
    return lo


def row(n, delta, label, bias, other=""):
    sites = len(delta)
    nmax = max(10000, n, other or 0)
    slopes = [abs(Q(2*n, 5)+Q(d, 1000)) for d in delta]
    reports = [measure(nmax, q, bias) for q in slopes]
    estimated = [invert(nmax, r) for r in reports]
    first = s.decision(estimated[0], sites)
    answer = s.decision(Q(sum(estimated), sites), sites)
    plain = ""
    if n == nmax and label == "pure" and not bias:
        plain = s.decision(s.invert(reports[0]), sites)
    pad = [""]*(4-sites)
    return [nmax, n, other, sites, label, bias, *reports, *pad,
            *estimated, *pad, first, answer, plain]


def generate():
    tests, controls = [], []
    for n in COUNTS:
        for harmonic, label in [(0, "pure"), (2, "+two"), (-2, "-two"),
                                (3, "+three"), (-3, "-three")]:
            d = [0]*3
            if abs(harmonic) == 2:
                d = [104*harmonic, -52*harmonic, -52*harmonic]
            if abs(harmonic) == 3:
                d = [40*harmonic]*3
            for bias in (-5000, 0, 5000):
                tests.append(row(n, d, label, bias))
    for n in (0, 1, 5, 10**12):
        for sign, label in [(1, "+two"), (-1, "-two")]:
            for bias in (-5000, 0, 5000):
                controls.append(row(n, [208*sign, -208*sign]*2, label, bias))
    for top in COUNTS[-4:]:
        controls.append(row(top-1, [200]*2, "opposite", 0, top))
        controls.append(row(top-1, [200]*3, "large", 0, top))
    controls.append(row(0, [-249, 249, 249], "zero_one", 0, 1))
    return tests, controls


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, rows in zip(("tests", "controls"), generate()):
        with (HERE/(name+".csv")).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(("N", *s.FIELDS, "plain"))
            writer.writerows(rows)
        single = [r for r in rows if not r[2]]
        print(name, len(rows), "first wrong", sum(r[-3] != r[1] for r in single),
              "mean wrong", sum(r[-2] != r[1] for r in single))
