"""Check exact dipole integrals, integer nonlinear updates and winding runs."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import cos, factorial as fact, gcd, pi, sin
from pathlib import Path
import csv
import sys


HERE = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Checks require Python assertions.")


def read(key):
    with (HERE/(key+".csv")).open() as stream:
        yield from csv.DictReader(stream)


def coeff(l, m):
    # Differentiate the explicit factorial formula for P_l.
    for j in range((l-m)//2+1):
        k = l-2*j-m
        yield k, F((-1)**j*fact(2*l-2*j), (2**l)*fact(j)*fact(l-j)*fact(k))


def dipole(l, m, ll, mm):
    if abs(m-mm) > 1:
        return 0
    power = (abs(m)+abs(mm)+abs(m-mm))//2
    result = 0
    for k, p in coeff(l, abs(m)):
        for h, q in coeff(ll, abs(mm)):
            e = k+h+int(m == mm)
            if e % 2 == 0:
                weight = F(2, e+1)
                for i in range(1, power+1):
                    weight *= F(2*i, e+2*i+1)
                result += p*q*weight
    return result


def angular(detail):
    expected = {(n, l, m, k, a, b) for n in range(2, 10) for k in (1, 2) if k < n
                for l in range(n) for m in range(-l, l+1) for a in range(k) for b in range(-a, a+1)}
    scores = defaultdict(Counter)
    grouped = defaultdict(Counter)
    by_lower = Counter()
    for row in read("angular"):
        key = tuple(int(row[s]) for s in ("n", "l", "m", "nf", "lf", "mf"))
        expected.remove(key)
        n, l, m, k, a, b = key
        value = F(row["angular"])
        assert value == dipole(l, m, a, b)
        assert bool(value) == (abs(l-a) == 1 and abs(m-b) <= 1)
        grouped[n, k, m, b][bool(value)] += 1
        by_lower[k, bool(value)] += 1
        for column, match in (("plane", abs(m-b) == 1), ("scalar_and_plane", abs(m-b) <= 1),
                              ("double", abs(m-b) == 2)):
            assert int(row[column]) == int(match)
            scores[column][bool(value), match] += 1
    assert not expected
    errors = sum(min(c[False], c[True]) for c in grouped.values())
    if detail:
        print("angular by lower and permission", by_lower)
        for key, counts in scores.items():
            print(key, "true positive, false positive, miss, true negative",
                  *(counts[z] for z in ((True, True), (False, True), (True, False), (False, False))))
        print("mixed labels", sum(len(c) == 2 for c in grouped.values()), "/", len(grouped),
              "minimum label errors", errors)
    return by_lower.total()


def packed_product(row):
    # Evaluate at a large power of two, fold powers cyclically, then unpack.
    # In each digit at most n² products contribute, each at most max|row|³.
    n = len(row)
    bound = n*n*max(map(abs, row))**3
    width = (bound.bit_length()+9)//8
    bits = 8*width
    unit = 1 << bits
    wrap = (1 << (bits*n))-1
    half = unit//2
    assert bound < half-1
    p = sum(x << (bits*i) for i, x in enumerate(row))
    mirror = sum(x << (bits*((-i) % n)) for i, x in enumerate(row))
    biased = (p*p*mirror+half*(wrap//(unit-1))) % wrap
    buf = biased.to_bytes(n*width, "little")
    return [int.from_bytes(buf[i:i+width], "little")-half for i in range(0, len(buf), width)]


def replay_modes(n, b, cubic, k, records):
    # Use a fixed common scaling for the first two layers and evaluate the
    # cubic by packed integer powers instead of coefficient pair loops.
    scale = b.denominator
    old = [[scale]+[0]*(n-1) for _ in range(n)]
    u = [r.copy() for r in old]
    for j, p in enumerate(u):
        p[(2*j) % n] += b.numerator
    onsets = []
    for t in range(k+3):
        den, v = records.pop((n, b, cubic, t))
        assert den > 0 and len(v) == 2*n//3 and gcd(den, *v) == 1
        current = u if t else old
        raw = [sum(row[(j+x) % n] for j, row in enumerate(current)) for x in range(n)]
        for x, num in enumerate(v):
            assert num*scale*n == den*(raw[x]-raw[x % (n//3)+2*n//3])
        if any(v):
            onsets.append(t)
        if t <= k+1:
            first = (-1)**k*(b/17)**((n-1)//2)*(1+b)
            assert not any(v[1:])
            assert F(v[0], den) == (first if cubic and t == k+1 else 0)
        if t == 0 or t == k+2:
            continue
        # old and u contain numerators on the same scale here.
        rescale = scale*scale
        out = []
        for j, row in enumerate(u):
            correction = packed_product(row) if cubic else [0]*n
            out.append([rescale*(31*x+y+z-15*p)-c for x, y, z, p, c in
                        zip(row, u[(j+1) % n], u[j-1], old[j], correction)])
        old = [[17*rescale*x for x in row] for row in u]
        u = out
        scale *= 17*rescale
    return onsets[0] if onsets else None


def modes(detail):
    records = {}
    for row in read("modes"):
        key = int(row["n"]), F(row["b"]), int(row["cubic"]), int(row["tick"])
        assert key not in records
        records[key] = int(row["denominator"]), list(map(int, row["residue"].split()))
    count = len(records)
    for k in (2, 3, 4):
        n = 3**k
        for b in map(F, ("1/2", "1", "-1", "2")):
            assert replay_modes(n, b, 0, k, records) is None
            value = (-1)**k*(b/17)**((n-1)//2)*(1+b)
            t = replay_modes(n, b, 1, k, records)
            if detail:
                print("mode", n, str(b), "predicted, observed onset", k+1+int(b == -1), t,
                      "at first possible", float(value), "below nominal", 0 < abs(value) < F(1, 2**52))
    assert not records
    return count


def read_turn(vertices, rec):
    radius, turns = float("inf"), 0
    for p, w in zip(vertices[-1:]+vertices[:-1], vertices):
        determinant = (p.conjugate()*w).imag
        if p.imag <= 0 < w.imag and determinant > 0:
            turns += 1
        if w.imag <= 0 < p.imag and determinant < 0:
            turns -= 1
        v = w-p
        if (p.conjugate()*v).real < 0 < (w.conjugate()*v).real:
            low = abs(determinant)/abs(v)
        else:
            low = min(abs(p), abs(w))
        radius = min(radius, low)
    difference = abs(radius-float(rec["minimum"]))
    observed = rec["winding"]
    assert observed == ("?" if radius <= 1e-9 else str(turns))
    return difference


def pulse(kind, n, q):
    dt = 9/n
    if kind == "rotating":
        initial = [3*complex(cos(.137+2*pi*q*j/n), sin(.137+2*pi*q*j/n)) for j in range(n)]
    else:
        initial = [3j*cos(2*pi*q*j/n) for j in range(n)]
    u = [1+0j]*n
    yield u
    v = [x*(1-dt/4) for x in initial]
    for _ in range(round(40/dt)):
        u = [x+dt*y for x, y in zip(u, v)]
        yield u
        lap = [(u[j-1]-w+u[(j+1) % n]-w)*(n/36)**2 for j, w in enumerate(u)]
        v = [((1-dt/4)*s+dt*(l+w-w*w*w.conjugate()))/(1+dt/4) for s, l, w in zip(v, lap, u)]


def threshold_values(n, q):
    # Find intersections with the negative real ray by Cartesian geometry.
    roots = []
    vertices = [complex(cos(2*pi*j*q/n+.137), sin(2*pi*j*q/n+.137)) for j in range(n)]
    for p, w in zip(vertices[-1:]+vertices[:-1], vertices):
        if p.imag > 0 > w.imag:
            x = p.real-p.imag*(w.real-p.real)/(w.imag-p.imag)
            assert x < 0
            roots.append(-1/x)
    g = gcd(q, n)
    roots.sort()
    assert len(roots) == q
    for i in range(0, q, g):
        assert roots[i+g-1]-roots[i] < 1e-12
    values = [1]+[(roots[k-1]+roots[k])/2 for k in range(g, q, g)]+[2]
    return vertices, values


def turns(detail):
    regular, tests = {}, defaultdict(list)
    for row in read("turns"):
        n, q, kind = int(row["n"]), int(row["q"]), row["kind"]
        if kind == "threshold":
            assert int(row["tick"]) == 1
            tests[n, q].append(row)
        else:
            key = kind, n, q, int(row["tick"])
            assert key not in regular and not row["b"]
            regular[key] = row
    count = len(regular)+sum(map(len, tests.values()))
    worst = 0
    decisions = defaultdict(Counter)
    for n in (36, 72):
        for k in (1, 2, 3, 4, 6):
            for q in (-k, k):
                for kind in ("balanced", "rotating"):
                    for t, u in enumerate(pulse(kind, n, q)):
                        rec = regular.pop((kind, n, q, t))
                        worst = max(worst, read_turn(u, rec))
                        w = None if rec["winding"] == "?" else int(rec["winding"])
                        current = w is not None and w % k == 0
                        decisions["multiples of q"][current] += 1
                        if kind == "balanced":
                            decisions["balanced zero"][w == 0] += 1
                        elif t*18 == n:
                            decisions["early q"][w == q] += 1
                        elif t*9 == 40*n:
                            if k != 4:
                                decisions["late value"][w == (0 if k == 6 else q)] += 1
                            if detail:
                                print("late", n, q, w)
    for n in (35, 36, 37):
        for q in (2, 3, 4, 6):
            vertices, values = threshold_values(n, q)
            for k, (rec, b) in enumerate(zip(tests.pop((n, q)), values, strict=True)):
                assert abs(float(rec["b"])-b) < 1e-12
                worst = max(worst, read_turn([1+b*x for x in vertices], rec))
                decisions["thresholds"][rec["winding"] == str(k*gcd(n, q))] += 1
    assert not regular and not tests
    assert worst < 1e-7, worst
    if detail:
        print("maximum change in minimum radius", worst)
        print(dict(decisions))
    return count


if __name__ == "__main__":
    details = "--details" in sys.argv
    a, m, t = angular(details), modes(details), turns(details)
    print("143 checked", a, "angular pairs,", m, "exact mode records and", t, "winding readings")
