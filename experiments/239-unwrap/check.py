"""Independent finite verification for 239, using Horner sums and centered phase lifts."""
import argparse
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
PI0 = Q(314159265358979323846, 10**20)
GRID = 2**72


def read(name):
    path = HERE/(name+".csv")
    if not path.is_file():
        folder = {"ordinal": "236-ordinal", "scales": "232-subsequences"}[name]
        path = HERE.parent/folder/"constants.csv"
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def table(name, key="item"):
    rows = read(name)
    mapping = {r[key]: r for r in rows}
    assert len(rows) == len(mapping)
    return mapping


def interval(x):
    return Q(x["lower"]), Q(x["upper"])


def verify_interval(record, a, b):
    assert interval(record) == (Q((a*2**80)//1, 2**80), -Q((-b*2**80)//1, 2**80))


def square_root(x):
    a = isqrt((x.numerator << 144)//x.denominator)
    assert Q(a*a, GRID**2) <= x < Q((a+1)**2, GRID**2)
    return Q(a, GRID)


def fraction(t):
    p = abs(t)
    b = p if p <= 1 else 1/p
    v = b/(1+square_root(b*b+1))
    total = Q(0)
    for k in range(71, 0, -2):
        total = Q(1, k)-v*v*total
    f = total*2*v/PI0
    if p <= 1:
        f = Q(1, 2)-f
    if t < 0:
        f = 1-f
    return Q((f*2**60)//1, 2**60)


def unit(x):
    return x-x//1


def signed(x):
    return unit(x+Q(1, 2))-Q(1, 2)


def signal(t, n, e, style):
    y = signed(t*n)
    if y == 0:
        assert style in ("missing", "large")
        return Q(10**6) if style == "large" else None
    w = y*PI0
    s, c = Q(1), Q(1)
    for k in range(32, 1, -2):
        c = 1-w*w*c/(k*(k-1))
        if k > 2:
            s = 1-w*w*s/((k-1)*(k-2))
    val = Q(1, 3)+Q(e*(1-2*(n % 2)), n*n)+(3*c)/(w*s*n)
    return Q((val*GRID)//1, GRID)


def estimate(y):
    groups = [tuple(y[j:j+4]) for j in (0, 4, 8)]
    def cross(a, b, c, d):
        if None in (a, b, c, d) or a == c or b == d:
            return Q(0)
        return ((b-a)/(c-a))*((d-c)/(d-b))
    r = sorted(cross(*row) for row in groups)[1]
    v = square_root(max(Q(0), 4*r-1))
    if v == 0:
        return Q(3, 8), Q(0), 1
    angle = fraction(1/v)
    phases = []
    for j, (a, b, c, d) in enumerate(groups):
        if None in (a, b, c) or b == c:
            phases.append(Q(0))
        else:
            z = (2*r*(a-c)/(b-c)-1)/v
            phases.append(unit(fraction(z)-4*j*angle))
    # Minimizing distance sum is equivalent to omitting the longest edge.
    lengths = [abs(signed(phases[i-1]-phases[(i+1) % 3])) for i in range(3)]
    return angle, phases[lengths.index(max(lengths))], 0


def lift(angle, length, phase):
    return angle-signed(length*angle-phase)/length


def spacing(lo, hi):
    return min(max(0, j*lo-k, k-j*hi) for j in range(1, 12) for k in range(12))


def verify(details):
    factors = table("ordinal")
    notes = table("constants")
    tests = table("controls", "test")
    failed = []
    def value(key, a, b=None):
        verify_interval(notes.pop(key), a, a if b is None else b)
    def score(key, margin, active=True):
        row = tests.pop(key)
        verify_interval(row, margin, margin)
        assert row["passed"] == (str(int(margin > 0)) if active else "")
        if active and margin <= 0:
            failed.append(key)

    left, right = interval(table("scales")["lambda"])
    score("branch", min(left-Q(387, 1000), Q(97, 250)-right))
    sep = spacing(left, right)
    value("spacing", sep)
    score("spacing", sep-Q(1, 20))
    verify_interval(factors["short_spacing"], sep, sep)
    leading = []
    for j in (0, 1):
        sine, cosine, a = (interval(factors[k])[j] for k in ("sine", "cosine", "amplitude"))
        leading.append((PI0+Q(j, 10**20))*a*sine*sine*cosine/2)
    value("leading", *leading)
    score("derivative", leading[0]-1)

    expected = set()
    for t in (Q(31, 80), Q(37, 96), Q(8, 21)):
        sep = spacing(t, t)
        key = f"spacing_{t.numerator}"
        value(key, sep)
        score(key, sep-Q(1, 25))
        for n in (256, 4096, 53760, 1048576):
            nodes = any(k % t.denominator == 0 for m in (n, n+isqrt(n)) for k in range(m, m+12))
            for code in (("missing", "large") if nodes else ("plain",)):
                for e in (0, 1):
                    expected.add(("regular", t, n, e, code))
    for s in (320, 1280):
        expected.add(("alias", Q(31, 80), 1+s*s, 0, "plain"))

    direct_errors = []
    cases = read("trials")
    for j, row in enumerate(cases, 1):
        n, s, e = [int(row[k]) for k in ("n", "step", "error")]
        kind, code = row["law"], row["node"]
        t = Q(row["lambda"])
        assert j == int(row["id"]) and s*s <= n < (s+1)**2
        expected.remove((kind, t, n, e, code))
        source = t if kind == "regular" else t+Q(1, n)
        data = [signal(source, k, e, code) for m in (n, n+s) for k in range(m, m+12)]
        e0, x, f = estimate(data[:12])
        e1, y, g = estimate(data[12:])
        mid = lift(e0, s, y-x)
        end = lift(mid, n, x)
        short = lift(e0, n, x)
        columns = "E E2 phase phase2 refined final direct fallback".split()
        assert tuple(Q(row[k]) for k in columns) == (e0, e1, x, y, mid, end, short, f+g), j
        active = n >= 4096 and kind == "regular"
        score(f"bridge_{j}", Q(1, 2)-abs(s*(mid-t)), active)
        score(f"branch_{j}", Q(1, 2)-abs(n*(end-t)), active)
        if kind == "regular":
            direct_errors.append(abs(n*(short-t)))
            score(f"scaled_{j}", 100-n*n*abs(end-t), active)
        else:
            baseline = [signal(t, k, e, code) for m in (n, n+s) for k in range(m, m+12)]
            limit = max(abs(a-b)*n*s for a, b in zip(data, baseline, strict=True))
            value(f"alias_size_{s}", limit)
            score(f"proximity_{s}", 1000-limit)
            score(f"alias_{j}", n*abs(end-t)-Q(1, 2))
            score(f"shift_{j}", 100-n*n*abs(end-source))
    score("direct_failure", max(direct_errors)-Q(1, 2))
    assert not expected and not tests and not notes
    if details:
        print("239 independent finite checks:", len(cases), "trials, misses:", failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
