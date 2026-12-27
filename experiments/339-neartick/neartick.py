"""Certify the minimum cost bridge by a centered binomial expansion."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
SCALE = 1 << 128
GRID = 1 << 40
POINTS = [F(k, 8) for k in (4, 5, 6, 7, 8, 9, 10, 12)] + [F(2**k) for k in range(1, 7)]
CROSS = F(25, 16)
DEGREE = 160


def bounds(x):
    return x*SCALE//1, -(-x*SCALE//1)


def root(x):
    n = isqrt(x*SCALE**2//1)
    assert n*n <= x*SCALE**2 < (n+1)**2
    return F(n, SCALE), F(n+1, SCALE)


def coefficients():
    # m[k] is the moment of (2s³−1)^k. The extra s³ for J₃
    # amounts to replacing m[k] with (m[k]+m[k+1])/2.
    m = [F(1)]
    for k in range(1, DEGREE+2):
        m.append((1-3*k*m[-1])/(1+3*k))
    a = F(1)
    series = [], []
    for k in range(DEGREE+1):
        series[0].append(bounds(a*m[k]))
        series[1].append(bounds(a*(m[k]+m[k+1])/2))
        a *= F(-2*k-1, 2*k+2)
    return series


SERIES = coefficients()


def integrate(t, table):
    denominator = 2*t*t+1
    assert denominator >= F(3, 2)
    a, b = denominator.numerator, denominator.denominator
    lo = hi = 0
    for low, high in reversed(table):
        lo = low + lo*b//a
        hi = high - (-hi*b//a)
    radius = bounds(3*F(2, 3)**(DEGREE+1))[1]
    lower, upper = root(denominator/2)
    left, right = F(lo-radius, SCALE)/upper, F(hi+radius, SCALE)/lower
    assert 0 < left <= right < left + F(1, 10**15)
    return left, right


def overlaps(pair, other):
    assert max(pair[0], other[0]) <= min(pair[1], other[1])


def evaluate(t):
    u, v = integrate(t, SERIES[0]), integrate(t, SERIES[1])
    overlaps(root(1+t*t), tuple(t*t*x + 5*y/2 for x, y in zip(u, v, strict=True)))
    c = tuple(F(4, 5)+2*y for y in v)
    z = 2*u[0]/c[1], 2*u[1]/c[0]
    r = tuple((t*x)**2 for x in c)
    value = tuple((c[i]**2+z[i]*r[i])/2 for i in (0, 1))
    # Compare the integrated derivative cost with the two-arc lower bound.
    dual = tuple(4*c[i]/5+2*c[i]*(v[i]+t*t*u[i])
                 -(c[1-i]**2+z[1-i]*r[1-i])/2 for i in (0, 1))
    overlaps(value, dual)
    for lo, hi in (value, dual):
        assert 0 < lo <= hi < lo + F(1, 10**12)

    assert F(4, 5) < c[0] <= c[1] < F(8, 5)
    assert z[1]**2*r[1] < 4
    assert (F(4, 5)+2*v[0])/c[1] <= 1 <= (F(4, 5)+2*v[1])/c[0]
    gap = tuple(value[i]-2/z[i] for i in (0, 1))
    assert F(8, 25) < gap[0] <= gap[1] < F(32, 25) < value[0]
    tall = tuple(25*x/32 for x in value)
    close = tuple(z[i]*value[i]/2 for i in (0, 1))
    ratio = tuple(min(a, b) for a, b in zip(tall, close, strict=True))
    return dict(t=t, c=c, z=z, r=r, cost=value, gap=gap, tall=tall,
                close=close, ratio=ratio)


def increasing(first, last):
    assert first[1] < last[0]


def round6(pair):
    lo, hi = (x*10**6+F(1, 2) for x in pair)
    assert lo <= hi and lo//1 == hi//1
    return lo//1


def require_interval(pair, lower, upper, label, misses):
    lo, hi = pair
    if lower < lo and hi < upper:
        return
    assert hi <= lower or lo >= upper
    misses.append(label)


def trace(misses):
    rows = [evaluate(t) for t in POINTS]
    for a, b in zip(rows, rows[1:]):
        for key in ("c", "z", "close", "gap"):
            increasing(b[key], a[key])
        for key in ("r", "cost"):
            increasing(a[key], b[key])
        # Slope of F between the z endpoints, negated and doubled.
        secant = tuple(2*(b["cost"][i]-a["cost"][1-i])/(a["z"][1-i]-b["z"][i])
                       for i in (0, 1))
        increasing(a["r"], secant)
        increasing(secant, b["r"])
    require_interval(rows[-1]["gap"], F(32, 100), F(33, 100), "tiny bridge", misses)
    # Prove which tested value wins before checking the prediction.
    winner = max(rows, key=lambda row: row["ratio"][0])
    for row in rows:
        if row is not winner:
            increasing(row["ratio"], winner["ratio"])
    if winner["t"] not in (F(7, 8), 1):
        misses.append("grid peak")
    return rows


def crossover(rows, misses):
    left, right = GRID//2, 2*GRID
    assert rows[0]["z"][0] > CROSS > rows[8]["z"][1]
    while right-left > 1:
        mid = (left+right)//2
        low, high = evaluate(F(mid, GRID))["z"]
        if low > CROSS:
            left = mid
        else:
            assert high < CROSS
            right = mid
    ts = F(left, GRID), F(right, GRID)
    a, b = (evaluate(t) for t in ts)
    assert a["z"][0] > CROSS > b["z"][1]
    value = a["cost"][0], b["cost"][1]
    ratio = tuple(25*x/32 for x in value)
    for row in rows:
        increasing(row["ratio"], ratio)
    require_interval(ts, F(7, 8), 1, "critical t", misses)
    require_interval(ratio, F(135, 100), F(145, 100), "critical ratio", misses)
    return left, right, round6(ts), round6(value), round6(ratio)


def save(file, header, rows):
    with (BASE / file).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    misses = []
    data = trace(misses)
    peak = crossover(data, misses)
    fields = "c z cost gap tall close ratio".split()
    save("bridges.csv", "t c6 z6 cost6 gap6 tall6 close6 ratio6",
         ((row["t"], *(round6(row[k]) for k in fields)) for row in data))
    save("crossover.csv", "left right t6 cost6 ratio6", [peak])
    print("339 traced", len(data), "bridges and one crossover. Misses", misses)
