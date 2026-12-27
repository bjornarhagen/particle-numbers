"""Reconstruct signed port sums from independently propagated fields."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from math import sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ALIAS = HERE/"replay553.py"
if not ALIAS.is_file():
    ALIAS = HERE.parent/"553-coherent"/"check.py"
SPEC = spec_from_file_location("replay553", ALIAS)
solver = module_from_spec(SPEC)
SPEC.loader.exec_module(solver)
ROOT2 = sqrt(2)


def scans(a, b):
    n = len(a)
    shifted = np.roll(a, n//2)
    assert np.max(np.abs(shifted-b)) < 1e-8
    sign = np.full(n, -1)
    sign[n//4:3*n//4] = 1
    sign[[n//4, 3*n//4]] = 0
    norm = np.sum(solver.fd.size2(a)+solver.fd.size2(b))
    mixed = a.conj()*b
    c = 2*np.sum(mixed.real)/norm
    h = 2*np.sum(sign*mixed.imag)/norm
    assert abs(np.sum(mixed.imag))/norm < 1e-8
    marginal = [c, 0., c/ROOT2, c/ROOT2]
    result = []
    # These are all powers of actual fields, evaluated as mean products.
    # The second and third tests are a sign reversal and loss of a cross term.
    for term in (h, -h, 0.):
        result.append([*marginal, 1/ROOT2, 1/ROOT2, term/ROOT2, -term/ROOT2,
                       ROOT2*(1+term)])
    # Independent signs, then a single common uniform threshold.
    same = 1-abs(c-c/ROOT2)
    other = 1-abs(c/ROOT2)
    result.append([*marginal, c*c/ROOT2, c*c/ROOT2, 0., 0., ROOT2*c*c])
    result.append([*marginal, same, same, other, other, 2*same])
    for a0, a1, b0, b1, e00, e01, e10, e11, score in result:
        assert abs(e00+e01+e10-e11-score) < 1e-8
        for x, y, corr in [(a0, b0, e00), (a0, b1, e01),
                           (a1, b0, e10), (a1, b1, e11)]:
            joint = [(1+i*x+j*y+i*j*corr)/4 for i in (1, -1) for j in (1, -1)]
            assert min(joint) >= -1e-8 and abs(sum(joint)-1) < 1e-8
            assert abs(joint[0]+joint[1]-(1+x)/2) < 1e-8
            assert abs(joint[0]+joint[2]-(1+y)/2) < 1e-8
    return norm/n, np.array(result)


def solve(radius, level, table):
    ring = solver.Ring(radius, level)
    fields = [ring.initial(0, j, radius) for j in range(2)]
    reference = [ring.balance(y, p, 2) for y, p in fields]
    values = []
    for j in range(225):
        if j:
            for idx, (y, p) in enumerate(fields):
                ring.tick(y, p, 2)
                assert np.max(np.abs(ring.balance(y, p, 2)-reference[idx])) < 1e-5
        prior = table[j]
        assert prior[:3] == [0, radius, j]
        total, expected = scans(fields[0][0][0], fields[1][0][0])
        assert abs(prior[3]*1e-7-total) < 1e-5
        assert abs(prior[4]*1e-7-expected[0, 0]) < 1e-5
        values.append(expected)
    return np.array(values)


def load(source, size, heading=False):
    with source.open(newline="") as handle:
        reader = csv.reader(handle)
        names = next(reader)
        if heading:
            assert names == "mode R l a0 a1 b0 b1 e00 e01 e10 e11 score".split()
        rows = [list(map(int, row)) for row in reader]
    assert len(rows) == size and all(len(r) == len(names) for r in rows)
    return rows


def verify(details):
    alias = HERE/"553-tests.csv"
    if not alias.is_file():
        alias = HERE.parent/"553-coherent"/"tests.csv"
    before = load(alias, 450)
    reports = load(HERE/"tests.csv", 450, True)+load(HERE/"controls.csv", 1800, True)
    misses = []
    for r, radius in enumerate((12, 24)):
        previous = before[225*r:225*(r+1)]
        coarse = solve(radius, 1, previous)
        high = solve(radius, 2, previous)
        change = np.max(np.abs(high-coarse))
        stored = np.zeros_like(high)
        for j in range(225):
            for mode in range(5):
                row = reports[450*mode+225*r+j]
                assert row[:3] == [mode, radius, j]
                stored[j, mode, :] = np.array(row[3:])*1e-7
        cross = np.max(np.abs(stored-high))
        assert max(change, cross) < .0002, (radius, change, cross)
        assert np.max(np.abs(high[:, 2:, -1])) <= 2+1e-8
        if high[122, 0, -1] <= 2:
            misses.append(radius)
        if details:
            print("radius", radius, "change", change, "cross", cross,
                  "scores at 122", high[122, :, -1].tolist())
            for mode in (0, 1):
                score = high[:, mode, -1]
                flips = np.flatnonzero((score > 2) != (coarse[:, mode, -1] > 2))
                close = np.flatnonzero(np.abs(score-2) <= .0002)
                print("mode", mode, "above 2", np.sum(score > 2), "closest",
                      np.min(np.abs(score-2)), "flips", flips.tolist(),
                      "within tolerance", close.tolist())
    print("557 verified 450 main, 1800 control rows. Misses", misses)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
