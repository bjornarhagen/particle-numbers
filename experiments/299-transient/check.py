"""Replay 299 by mode, using integer bounds and a Horner exponential."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial
from pathlib import Path

BASE = Path(__file__).resolve().parent
Q = 2**64


def sequence(real, imag, length):
    # Exact rational Horner evaluation of a degree-20 exponential.
    x, y = F(1), F(0)
    for k in range(20, 0, -1):
        x, y = 1+(real*x-imag*y)/(128*k), (imag*x+real*y)/(128*k)
    u, v = int(x*Q//1), int(y*Q//1)
    a, b = Q, 0
    yield a, b
    for _ in range(length):
        a, b = (u*a-v*b) >> 64, (v*a+u*b) >> 64
        yield a, b


def columns():
    cols = [[] for _ in range(257)]
    hist = [[0]*17 for _ in cols]
    count = 0
    for folder, name, alias, end in (("156-persist", "steps", "steps156", 208),
                                     ("168-scale", "propagation", "propagation", 320)):
        f = BASE.parent/folder/(name+".csv")
        if not f.is_file():
            f = BASE/(alias+".csv")
        with f.open(newline="") as stream:
            for rec in csv.DictReader(stream):
                if rec.get("id") == "1":
                    continue
                count += 1
                assert int(rec["step"]) == count
                data = iter(map(int, rec["coefficients"].split()))
                values = [0]*257
                for p in range(17):
                    for i in range(257):
                        k = next(data)
                        values[i] += k << (16-p)
                        hist[i][p] += abs(k)
                assert next(data, None) is None
                for col, value in zip(cols, values):
                    col.append(value)
        assert count == end
    assert sum(sum(map(abs, col)) for col in cols) < 10000*2**100
    return cols, hist


def spectrum():
    coeff = {}
    d0 = F(0)
    d1 = F(1, 1000)
    for k, (table, weights) in enumerate(zip(*columns()), -128):
        scale = F(abs(k)+1, 64)
        for p, w in enumerate(weights):
            d0 += w*((scale+p)**2-p)
        series = list(sequence(-1, -k, 639))[1::2]
        a = sum(x*m for (x, y), m in zip(series, table))
        b = sum(y*m for (x, y), m in zip(series, table))
        d1 += F(abs(k)*(abs(a)+abs(b)), 2**164)
        coeff[k] = a, b
    return coeff, d0/(24*2**84), d1


def constants():
    assert 128**2+1 < (128*F(101, 100))**2
    assert 4*F(101, 100)**21/factorial(21) + F(2, Q) < F(1, 2**59)
    assert 52000*F(1, 2**57) < F(1, 2**40)
    assert 3*10000*F(1, 2**40) < F(1, 1000)
    assert 128*10000*F(1, 2**40) < F(1, 1000)
    assert F(22, 7)-F(402, 128) < F(1, 128)
    assert sum(F(5**j, factorial(j)) for j in range(16)) > 148
    assert F(1, 256)+F(2, 37) < F(59, 1000)
    start = F(5, 4)
    assert 6*(start**2-1)**2 > F(939, 1000)
    assert 2*(F(8, 3)-2-start**3/3+start)**2 > F(939, 1000)**2


def test_loops():
    for first in (-1, 1):
        for target in range(-4, 5):
            orient = 1 if target > 0 else -1
            x = -orient
            path = [(x, 1)]
            for _ in range(abs(target)):
                for z in (-2, 2):
                    left = (z < 0) == (first == orient)
                    f, g = (z, 0) if left else (0, z)
                    v = 1+first*(f*f-g*g)
                    y = 1+f+g
                    assert (v > 0) == (x < 0) and y*z > 0
                    assert v-first*(f*f-g*g) == 1
                    path.append((x, y))
                    x += F(2*v, abs(v))
                    path.append((x, y))
                    assert abs(x) == 1
            assert x == -orient
            path.append(path[0])
            area = 0
            count = 0
            for (a, b), (c, d) in zip(path, path[1:]):
                area += a*d-b*c
                if b*d < 0 and a < 0:
                    count += 1 if b > d else -1
            assert count == target and area == 16*target


def verify(details):
    constants()
    test_loops()
    coeff, d0, d1 = spectrum()
    phases = list(sequence(0, 1, 402*128))
    with (BASE/"rays.csv").open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == ("l low high opposite_low opposite_high cell_low cell_high "
                              "opposite_cell_low opposite_cell_high D0 D1").split()
        result = [list(map(int, r)) for r in rows]
    assert len(result) == 403
    count = 0
    smallest = min(min(row[5], row[7]) for row in result)
    for i, row in enumerate(result):
        expect = [i]
        for width in (0, F(1, 256)):
            cost = F(6, 100)+d0+d1*width
            for parity in (1, -1):
                total = coeff[0][0]*Q
                for k in range(1, 129):
                    a, b = phases[i*k]
                    re = coeff[k][0]+coeff[-k][0]
                    im = coeff[-k][1]-coeff[k][1]
                    total += parity**k*(re*a+im*b)
                value = F(total, 2**228)
                expect += [(value-cost)*1000000//1, -(((-value-cost)*1000000)//1)]
        expect += [-((-d*1000000)//1) for d in (d0, d1)]
        assert row == expect, (row, expect)
        if i and (min(row[1], row[3]) > 0 or max(row[2], row[4]) < 0):
            count += 1
    if details:
        print("l=32", result[32])
        print("same strict sign pairs with l>=1", count, "least cell lower bound", smallest)
    print("299 checked 403 ray pairs and 18 loop controls using the 156 and 168 estimates")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
