"""Replay both weighted integrals and verify all synthetic decisions."""
import argparse
import csv
from fractions import Fraction as F
from math import comb
from pathlib import Path
from runpy import run_path


BASE = Path(__file__).resolve().parent
S = 2**80
SCALE = 10**6


def source(local, original):
    f = BASE / local
    return f if f.exists() else BASE.parent / "320-moving" / original


def replay(centers):
    old = run_path(str(source("replay320.py", "check.py")))
    weights = old["weights"]()
    angles = [old["angles"](z) for z in centers]
    total = [0, 0]
    peak = last_h = 0
    quad = mass = angular = F(0)
    for h, step, degree, columns, bound in old["stream"]():
        if h != last_h:
            last_h = h
            first = -8*h
            envelope = old["envelope"](h, degree)
            clock = {n: old["clocks"](h, n, 1, 16*step) for n in range(first, 1-first)}
        peak = max(peak, bound)
        fields = [[[0, 0] for _ in weights] for _ in centers]
        sums = [0]*5
        mt = 0
        for n, column in enumerate(columns, first):
            sizes = list(map(abs, column))
            mt += abs(n)*sum(sizes)
            for i, r in enumerate(envelope[abs(n)]):
                sums[i] += sum(v*a for v, a in zip(sizes, r, strict=True))
            coeff = [column[p] << (4*(16-p)) for p in range(degree, -1, -1)]
            factors = [row[128+n] for row in angles]
            for j, (x, y) in enumerate(next(clock[n])):
                val = 0
                for a in coeff:
                    val = j*val+a
                real, imag = val*x, val*y
                for field, (co, si) in zip(fields, factors):
                    field[j][0] += real*co-imag*si
                    field[j][1] += imag*co+real*si
        # Im(Z^2)/2, with both Z evaluated on the damped clock.
        for i, field in enumerate(fields):
            for (x, y), wt in zip(field, weights, strict=True):
                total[i] += wt*x*y*(16//h)
        m = [F(v, S*(4*h)**i) for i, v in enumerate(sums)]
        assert m[0] < 100
        mass += m[0]/h
        angular += m[0]*F(mt, S*h)
        quad += sum(comb(4, i)*m[i]*m[4-i] for i in range(5))/(360*16**4*h)
    assert peak > 0
    delta = F(99*peak, 8*2**128)
    error = quad+delta*mass+72*delta**2+F(1, 10**9)+F(1, 10**12)
    return [F(x, 768*old["FIELD"]**2) for x in total], error, angular


def limits():
    assert 1512**2 < 229*100**2 < 1514**2
    assert (15+16*F(9, 100)**2)**2 < 229 < (15+16*F(1, 10)**2)**2
    assert 16*96824583**2 < 15*10**16 < 16*96824584**2
    e = 1
    for j in range(50, 0, -1):
        e = 1+e*F(18, j)
    assert e > 60000000 and e**2 > F(81, 25)*10**12
    shifts = []
    for b, a, c, d in ((15, 106, 93, 16), (16, 107, 94, 15)):
        # All four input integers represent hundredths.
        shifts.append(F(b, 2)*(F(a, d*d+625)+F(c, d*d+5625)))
    return shifts


def read(file, header):
    with file.open(newline="") as f:
        data = csv.reader(f)
        assert next(data) == header.split()
        return list(data)


def verify_bounds(details):
    d = limits()
    roots = read(source("roots320.csv", "roots.csv"),
                 "root center radius9 value9 error9 lower6 upper6")
    assert [r[0] for r in roots] == ["a", "b"]
    values, err, mt = replay([F(r[1]) for r in roots])
    saved = read(BASE / "thresholds.csv",
                 "root W_low W_high p0_low p0_high p1_low p1_high "
                 "shift0_low shift0_high shift1_low shift1_high")
    failures = []
    for root, value, row in zip(roots, values, saved, strict=True):
        tag = root[0]
        assert row[0] == tag
        radius = F(int(root[2]), 10**9)
        assert 0 < radius < F(1, 100000)
        pad = err+mt*radius
        l = [F(int(x), SCALE) for x in root[-2:]]
        assert l[0] < l[1] < 0
        rho = [F(i, 10**8) for i in (96824583, 96824584)]
        ranges = [(value-pad, value+pad),
                  [a*a/r for a in l for r in rho],
                  [(4*a-1)/(4*r) for a in l for r in rho],
                  [-2*a*b for a in l for b in d], d]
        bounds = [(min(r)*SCALE//1, -(-max(r)*SCALE//1)) for r in ranges]
        assert [int(v) for v in row[1:]] == [x for pair in bounds for x in pair]
        (u, v), (p, q), (x, y), s0, s1 = bounds
        checks = {"sign of W": u*v > 0, "width of W": v-u < 1000,
                  "positive p0": p > 0, "width of p0": q-p < 20000,
                  "negative p1": y < 0, "width of p1": y-x < 3000,
                  "positive shifts": min(s0+s1) > 0}
        failures.extend((tag, key) for key, ok in checks.items() if not ok)
        if details:
            print("323", tag, "W, p0, p1, shift0, shift1 in millionths", bounds)
    return failures


def verify_rules():
    rows = read(BASE / "regimes.csv", "M N q threshold slope rule")
    expected = {}
    for m in (64, -64):
        for n in (-3, 0, 3):
            if m > 0:
                # Stationarity gives g. At zero minimum V=1/4-f/2+Ng/2.
                g = F(-n, 2*m)
                f = F(1, 2)+n*g
                contact = 1/(2*f)
                lam = 0
                assert f > 0 and 1+f+g > 0 and 5*m > (n+1)**2
                grid = [-1, 0, contact/2, contact, 2*contact]
                labels = ["all", "all", "at_least_minus_one", "at_least_minus_one", "three"]
            else:
                # For H=0 with g=-1-f, V has a double root. Eliminate
                # its quadratic coefficient using 2V - f dV/df = 0.
                f = F(1+4*(m-n), 2*(1+n-2*m))
                g = -1-f
                lam = n+2*m*g
                contact = (lam+1)/(2*f)
                assert lam > 0 and contact < 0 and f != 0
                grid = [2*contact, contact, contact/2, 0, 1]
                labels = ["negative", "all", "all", "all", "all"]

            def slope(q):
                return F(1, 4)-f+q*f*f+n*g+m*g*g

            assert slope(contact) == 0
            assert -1+2*contact*f == n+2*m*g == lam
            for first, second in ((1, 0), (0, 1)):
                # Translate the input displacements in the base quadratic,
                # retaining the coefficient of the translation parameter.
                source_term = n*second-first
                linear = 2*(contact*f*first+m*g*second)
                assert source_term+linear == lam*(first+second)
            for sign in (-1, 1):
                gap = F(sign, 100)
                assert slope(contact+gap) == gap*f*f != 0
            for q, label in zip(grid, labels, strict=True):
                assert slope(q) == (q-contact)*f*f
                expected[m, n, q] = contact, slope(q), label

    assert len(rows) == len(expected) == 30
    for m, n, q, contact, slope, rule in rows:
        key = int(m), int(n), F(q)
        assert (F(contact), F(slope), rule) == expected.pop(key)
        if key[0] > 0 and key[2] == 0:
            assert rule == "all" and rule != "at_least_minus_one"
        if key[2] == F(contact):
            assert rule != ("three" if key[0] > 0 else "negative")
    assert not expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    verify_rules()
    failures = verify_bounds(parser.parse_args().details)
    print("323 replayed both weighted integrals and 30 contact controls. Misses", failures)
    assert not failures, failures
