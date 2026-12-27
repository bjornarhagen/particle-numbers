"""Check continuum constants, endpoint boxes and all short words."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(file, fields):
    with (ROOT/file).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == fields.split()
        return [tuple(map(int, row)) for row in rows]


def estimates():
    t, a = Q(15, 100), Q(1, 1000)
    v, c = Q(102, 100), Q(1001, 1000)
    tail = Q(513, 1000)
    u = Q(107, 100)
    assert 2*c*c+16*v*v*a*a-1 < Q(1005, 1000)
    assert Q(1005, 1000)*v/2 < tail
    assert 1+tail*t*t < v
    assert c*(1+c) < Q(2004, 1000)
    assert c*v*v/(1-Q(2004, 1000)*t*t/2) < u
    assert 1+u*(a*t)**2 < c
    residual = Q(2004, 1000)*u+2*c*(v+1)*tail+2*u*a*a
    assert residual < Q(423, 100)
    assert residual/6+u*u*a*a < Q(72, 100)


def verify_budget(rows, details):
    labels = [(n, r, h) for n in [1024, 1536, 2048, 4096, 8192]
              for r in range(4) for h in [0, 1, 2, 10]]
    assert [row[:3] for row in rows] == labels
    estimates()
    failures = []
    for n, r, h, smaller, larger, bits in rows:
        length = Q(96, n)
        a = Q(1000+h, n*1000)
        times = [length*Q(96+s*r, 64) for s in [-1, 1]]
        assert max(times) <= Q(3, 20) and a <= Q(1, 1000)
        assert 8+4+17+r <= 32
        unit = (length/n)**2
        disturbance = Q(18, 25)*max(times)**4*a*a
        noise = unit/50
        assert unit/4+2*disturbance < 20*noise
        assert 1 <= 2**bits*noise < 2
        # Enumerate endpoints in raw intensity, before rescaling.
        vector_radius = Q(3*h, 1000)
        square_error = (3+vector_radius)**2-9
        for ideal, saved in ((1, smaller), (5, larger)):
            deficits = []
            for t, nu, sign, delta in product(times, (Q(15, 32), Q(1, 2)),
                                              (-1, 1), (-square_error, square_error)):
                mass2 = Q(1000+sign*h, 1000*n)**2*nu*length
                deficits.append(t*3*mass2/2+(ideal+delta)*unit/16)
            cut = 23*unit/18
            margin = cut-max(deficits) if ideal == 1 else min(deficits)-cut
            normalized = (margin-disturbance-noise)/unit
            assert saved <= normalized*10**12 < saved+1
        if min(smaller, larger) <= 0:
            failures.append((n, r, h))
    if details:
        print("primary", [r for r in rows if r[1:3] == (2, 2)])
        print("no certificate", failures)


def verify_records(rows, details):
    exact = []
    for n in range(6, 17, 2):
        records = []
        # Representatives with the first sign on each axis fixed to +.
        for values in product((-1, 1), repeat=n-2):
            word = (1, 1, *values)
            encoded = 0
            for i in range(n):
                square = (word[i-1]+word[(i+1) % n])**2+word[i]**2
                assert square in (1, 5)
                if square == 1:
                    encoded |= 1 << i
            records.append(encoded)
        even_bits = int("01"*(n//2), 2)
        for erase in (0, 1, 3, 5, 7, 15, even_bits):
            outputs = {bits & ~erase for bits in records}
            # Products give a binary linear map, so every pair difference
            # is the difference from the all-positive word for some input.
            distance = 0 if len(outputs) < len(records) else min(
                bits.bit_count() for bits in outputs if bits)
            exact.append((n, erase, len(outputs), distance))
    assert rows == exact
    if details:
        print("n=16 records", rows[-7:])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    tests = read("tests.csv", "n r h smaller12 larger12 adc")
    controls = read("controls.csv", "n mask classes distance")
    verify_budget(tests, details)
    verify_records(controls, details)
    print("624 verified", len(tests), len(controls))
