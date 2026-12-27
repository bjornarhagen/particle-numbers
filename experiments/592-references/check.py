"""Replay sector overlaps by a differential recurrence and the pointer by traces."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import comb, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
UNIT = 10**36


def read(name, headers):
    with (ROOT/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == headers.split()
        return [tuple(map(int, row)) for row in reader]


def weights(total, m, j):
    # (1+x)(1+t*x) P' = (m + n*t + N*t*x) P, t=i^j
    a, b, prev_a, prev_b = 1, 0, 0, 0
    for k in range(total+1):
        yield comb(total, k), a*a+b*b
        r = (total-m-k)*a+(total-k+1)*prev_a
        s = (total-m-k)*b+(total-k+1)*prev_b
        x, y = (-s, r) if j == 1 else (-r, -s)
        x += (m-k)*a
        y += (m-k)*b
        assert x % (k+1) == y % (k+1) == 0
        prev_a, prev_b, a, b = a, b, x//(k+1), y//(k+1)
    assert a == b == 0


def mean(total, m, j):
    n = total-m
    if j == 2:
        return Q(1, comb(total, m))
    return sum(Q(comb(m, k)*comb(n, k), 2**k*comb(total, m))
               for k in range(min(m, n)+1))


def stats(total, m, j):
    a = identical = Q(0)
    scale = 2**160
    lo = hi = 0
    for weight, norm in weights(total, m, j):
        a += Q(norm, weight)
        rad = weight*weight-norm
        if rad == 0:
            identical += weight
        x = isqrt(rad << 320)
        hi += weight*scale-x
        lo += weight*scale-x-int(x*x != (rad << 320))
    a /= 2**total
    assert a == mean(total, m, j)
    divisor = scale*2**(total+1)
    error = Q(lo, divisor), Q(hi, divisor)
    assert a/4 <= error[1] and error[0] <= a/2
    survival = 1-(a-identical/2**total)/2
    return a, error, survival


def sweep():
    table = iter(read("tests.csv", "N m j num den lower upper"))
    saved = 0
    for total in range(1, 65):
        results = {}
        for m, j in product(range(total+1), (1, 2)):
            a, interval, _ = stats(total, m, j)
            results[m, j] = interval
            if total <= 16 or total in (24, 32, 48, 64):
                row = next(table)
                assert row[:5] == (total, m, j, a.numerator, a.denominator)
                lo, hi = row[5:]
                assert 0 <= hi-lo <= 2
                assert lo <= UNIT*interval[0] <= UNIT*interval[1] <= hi
                saved += 1
        for m, j in results:
            assert results[m, j] == results[total-m, j]
            if abs(total-2*m) > 1:
                assert results[m, j][0] > results[total//2, j][1]
    assert next(table, None) is None and saved == 648


def tail():
    for total in range(65, 256):
        m = total//2
        b = sum(Q(u*u, w**3*2**total) for w, u in weights(total, m, 1))
        assert mean(total, m-1, 1) > mean(total, m, 1)+b
    # Constants used in the analytic bound for N >= 256.
    assert 4*256*257**5*6**254 < 7**254
    assert Q(257, 256)**6*Q(6, 7) < 1


def verify(details):
    sweep()
    tail()
    table = read("controls.csv",
                 "N m j error separate coherent dephased dropRef dropSignal")
    keys = ((t, m, j) for t in range(1, 7)
            for m in range(t+1) for j in (1, 2))
    disturbed = 0
    for row, (total, m, j) in zip(table, keys, strict=True):
        assert row[:3] == (total, m, j)
        _, (error, _), survival = stats(total, m, j)
        expected = [error, Q(1, 2), Q(1), survival,
                    stats(total-1, m-1, j)[1][0] if m else None,
                    stats(total-1, m, j)[1][0] if total > m else None]
        for measured, target in zip(row[3:], expected, strict=True):
            if target is None:
                assert measured == -1
            else:
                assert abs(measured-target*10**12) <= 2
        disturbed += int(survival < 1)
    if details:
        print("Disturbed", disturbed, "of", len(table))
        for j in (1, 2):
            print("64 balanced j", j, "error", float(stats(64, 32, j)[1][0]))
    print("592 verified 648 error bounds, 54 pointer trials and the balance certificate")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
