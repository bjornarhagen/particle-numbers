"""Check 297 via repeated inputs and four integrated brightnesses."""
import argparse
import csv
import cmath
from fractions import Fraction as F
import math
from pathlib import Path

BASE = Path(__file__).resolve().parent


def data(name, fields):
    with (BASE/name).open(newline="") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == fields.split()
        return list(reader)


def controls():
    # Integer tests in units of 1/sqrt(M).
    for pct, expected in ((49, (True, False)), (50, (False, False)), (51, (False, True))):
        assert (100-pct > 50, pct > 50) == expected
        if pct == 50:
            assert pct == 100-pct
    common = math.lcm(*range(1, 32))
    h = F(sum(common//k for k in range(1, 32)), common)
    lower = F(1414, 1000)*F(7, 11)
    upper = max(F(1415, 1000)*F(100, 471), F(100, 314))
    assert F(1414, 1000)**2 < 2 < F(1415, 1000)**2
    assert min(lower-F(100, 157), F(7, 11)-upper) > h/24+F(9, 100)


def check_samples():
    table = iter(data("samples.csv", "M top valid_sizes smallest first_edge last_edge"))
    for m in range(2, 33):
        end = m*m
        squares = {k*k for k in range(1, m+1)}
        hits = {1: [], -1: []}
        for size in range(1, end+1):
            matched = [0]*(end+1)
            for k in squares:
                first = k-size*((k-1)//size)
                for n in range(first, end+1, size):
                    matched[n] += 1
            for top in (1, -1):
                if top < 0:
                    for n in range(end, 0, -size):
                        matched[n] -= 2
                if {n for n, v in enumerate(matched) if v} == squares:
                    hits[top].append(size)
                if size == end-1:
                    assert matched[1] == matched[end] == 1+top
        for top in (1, -1):
            row = next(table)
            good = hits[top]
            assert good == ([end-1, end] if top == 1 else [end])
            assert list(map(int, row.values())) == [m, top, len(good), good[0], 1+top, 1+top]
    assert next(table, None) is None


def integral(rate):
    # Integral of exp(2 pi i rate t) computed from the two endpoints.
    if rate == 0:
        return 1
    w = 2j*math.pi*rate
    return (cmath.exp(w)-1)/w


def detector(m, law, top):
    ratios2 = {"half": 1/4, "critical": 1/2, "three_quarters": 9/16, "one": 1, "two": 4}

    def frequency(k):
        if law == "linear":
            return k
        if law == "quadratic":
            return k*k
        r2 = ratios2[law]*m**4
        return 2*k*k/(1+math.sqrt(1+k*k/r2))

    modes = [(frequency(k), (top if k == m else 1)/math.sqrt(m)) for k in range(1, m+1)]
    power = sum(a*b*integral(v-u) for u, a in modes for v, b in modes)
    assert abs(power.imag) < 1e-10
    phase = cmath.exp(0.7j)
    for n in range(1, m*m+1):
        cross = sum(a*integral(n-v) for v, a in modes)
        lights = [1 + power.real + 2*((q*phase).conjugate()*cross).real
                  for q in (1, -1, 1j, -1j)]
        assert min(lights) > -1e-10
        yield math.hypot(lights[0]-lights[1], lights[2]-lights[3])*math.sqrt(m)/4


def check_radius(details):
    table = data("radius.csv", "M law top min_square max_other false first_false "
                               "miss first_miss last_square neighbor")
    laws = "quadratic half critical three_quarters one two linear".split()
    keys = {(m, law, sign) for m in (8, 16, 32, 64) for law in laws for sign in (-1, 1)}
    for row in table:
        m, law, top = int(row["M"]), row["law"], int(row["top"])
        keys.remove((m, law, top))
        values = dict(enumerate(detector(m, law, top), 1))
        squares = {r*r for r in range(1, m+1)}
        other = values.keys()-squares
        assert min(abs(x-2/math.pi) for x in values.values()) > 1e-8
        lit = {i for i, x in values.items() if x > 2/math.pi}
        for name, errors in (("miss", squares-lit), ("false", lit-squares)):
            assert int(row[name]) == len(errors)
            assert row["first_"+name] == str(min(errors, default=""))
        assert abs(float(row["min_square"])-min(map(values.get, squares))) < 1e-8
        assert abs(float(row["max_other"])-max(map(values.get, other))) < 1e-8
        assert abs(float(row["last_square"])-values[m*m]) < 1e-8
        assert abs(float(row["neighbor"])-values[m*m-1]) < 1e-8
        if law == "linear":
            assert lit == set(range(1, m+1))
        elif details and lit != squares:
            print(m, law, top, "false", len(lit-squares), "miss", len(squares-lit))
    assert not keys


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    controls()
    check_samples()
    check_radius(parser.parse_args().details)
    print("297 checked 62 sampling rows, 56 spectrum rows and the margin controls")
