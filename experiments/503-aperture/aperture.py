"""503. Guaranteed intervals at a broad detector and ambiguous small arcs."""
import csv
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path


R = Q(5, 2)
EPS = Q(".000345")
FORCE = Q(".045")
SCALE = 10**9
U = 10**70
COUNTS = [0, 1, 2, 3, 4, 5, 7, 13, 34, 144, 1000, 10**6, 10**12, 10**18]
SETTINGS = [tuple(map(Q, row)) for row in (
    (".70", "1", ".0035"), (".75", "1", ".0035"), ("1", "1.035", ".020"),
    (".69", "1", ".0035"), ("1", "1.035", ".021"))]


def root(x):
    lo = Q(isqrt((x*U*U)//1), U)
    hi = lo if lo*lo == x else lo+Q(1, U)
    assert lo*lo <= x <= hi*hi
    return lo, hi


def minus(a, b):
    return a[0]-b[1], a[1]-b[0]


def floor(z):
    low = (z[0]*SCALE)//1
    assert low == (z[1]*SCALE)//1, "rounding open"
    return low


def ceil(z):
    return -floor((-z[1], -z[0]))


def checks():
    t = Q(".1")
    # Integrals of s^j times (1-s)^3 on the observation interval.
    def moment(j):
        return sum((-1)**i*comb(3, i)*t**(j+i+1)/(j+i+1) for i in range(4))
    upper = Q(17, 16)*(t-t*t/2)-moment(0)+moment(1)/2
    lower = upper-moment(2)/8
    assert Q(".01695") < lower < upper < Q(".01701")
    assert Q(".966") < (1-upper)**2 < (1-lower)**2 < Q(".967")
    assert 1+Q("1.05")**2 == (Q("1.495")-FORCE)**2
    assert Q(".965") < (1-Q(".0133"))**2-Q("1.495")*Q(".005")
    assert (1+Q(".0133"))**2+Q("1.495")*Q(".005") < Q("1.035")
    for w, baseline, _ in SETTINGS:
        mu = (1-w)/(4*w)
        assert mu < Q(".2") and 1 <= baseline < 1+Q(1, 16)-mu*mu
        if w >= Q(".7"):
            assert mu <= Q(3, 28)


def test(n, setting):
    w, baseline, tolerance = setting
    k, mu = n/R, (1-w)/(4*w)
    a, b = max(k-mu, Q(0))**2, k*k+2*k*mu+Q(1, 16)
    err = tolerance+EPS
    if n <= 2:
        low, high = root(Q(".966")+Q(".965")*a), root(Q(".967")+Q("1.035")*b)
    else:
        low, high = root(1+a), root(1+b)
        err += FORCE
    left = minus(low, (err, err))
    right = minus(high, (-err, -err))
    gaps = [minus(root(baseline+(k+Q(".2"))**2), right)]
    if n:
        gaps.append(minus(left, root(baseline+(k-Q(".2"))**2)))
    margin = tuple(min(edge) for edge in zip(*gaps))
    assert margin[0] > 0 or margin[1] < 0, "sign open"
    return floor(left), floor(right), floor(margin), int(margin[0] > 0)


def short_error():
    def partial(d):
        return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(16))
    pi = 16*partial(5)-4*partial(239)
    assert 16*Q(1, 33*5**33)+4*Q(1, 33*239**33) < Q(1, 10**20)
    return tuple(EPS+Q("1.0133")*Q(".4")*((pi+Q(s, 10**20))/40)**2
                 for s in (-1, 1))


def write(name, fields, rows):
    with Path(__file__).resolve().with_name(name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    checks()
    tests, controls, misses = [], [], []
    for i, setting in enumerate(SETTINGS, 1):
        rows = [(i, n, *test(n, setting)) for n in COUNTS]
        tests.extend(rows)
        want = {4: [1], 5: [0]}.get(i, [])
        if [row[1] for row in rows if not row[-1]] != want:
            misses.append(("coverage", i))
        if i in (1, 3):
            expected, lower, upper = (1, 300000, 600000) if i == 1 else (0, 600000, 900000)
            low = min(rows, key=lambda row: row[-2])
            if not (low[1] == expected and lower < low[-2] < upper):
                misses.append(("minimum", i))
    err = short_error()
    if not Q(".0028") < err[0] <= err[1] < Q(".0029"):
        misses.append("short")
    for n in COUNTS:
        middle = root(1+(n/R+Q(".2"))**2)
        lo = minus(middle, (FORCE, FORCE))
        hi = minus(middle, (-FORCE, -FORCE))
        controls.append((0, 1, 40, n, n+1, floor(lo), ceil(hi), ceil(err)))
    for p, q in ((1, 1), (7, 10), (3, 4)):
        for n in COUNTS:
            pair = q*(n+1), q*(n+2)
            assert all(f > 0 and p*f % q == 0 for f in pair)
            controls.append((1, p, q, *pair, 0, 0, 0))
    write("tests.csv", "case n low high margin certified", tests)
    write("controls.csv", "kind p q first second low high error", controls)
    print("503 wrote", len(tests), "intervals and", len(controls), "controls")
    print("503 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
