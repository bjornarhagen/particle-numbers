"""573. Independent replay using scaled detector dynamics and finite differences."""

import argparse
import csv
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from bisect import bisect_left, bisect_right
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"replay566.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"566-invariants"/"check.py"
SPEC = spec_from_file_location("replay566", SOURCE)
base = module_from_spec(SPEC)
SPEC.loader.exec_module(base)
SCALE = 10**10


class Moment(base.Flux):
    def read(self, y, p, t, g):
        self.sample_state(y, p, g)
        data = self.values(y, p)[0]
        self.qerr = max(self.qerr, abs(data[2]/self.charge-1))
        # Weighted gradient energy from integration by parts, see README.
        v = y[1]
        probe = base.fd.size2(v)
        gradient = -(v.conj()*self.laplace(y)[1]).real
        e = .5*(gradient+base.fd.size2(p[1])+probe)+4*self.b**2*probe**2
        first = np.sum(e*self.x)/self.cells
        return np.array([*data[:2], first-t*data[1]])/abs(data[2])


def trace(sign, cells, rate, verbose):
    m = Moment(cells, rate)
    y, p = m.begin((30, -5, 68, 71, 1, sign))
    m.charge = m.values(y, p)[0][2]
    m.qerr = 0.
    m.advance(y, p, 2, 103)
    target = (14848+433 if sign == 1 else 13184+440)/1024
    rows = []
    m.rate = 2048
    for i in range(5377):
        t = 12.875+i/2048
        obs = m.read(y, p, t, 2)
        rows.append(obs)
        if t == target:
            assert tuple(np.floor(65536*obs[:2]+.5)) == (154276, -137322)
            z, w = y.copy(), p.copy()
            m.switch(z, w)
            m.advance(z, w, 0, Fraction(8*int(-t*2048 % 2048), 2048))
            m.rate = rate
            at = int(t)+1
            for readout in (16, 20):
                m.advance(z, w, 0, (readout-at)*8)
                other = m.read(z, w, readout, 0)
                assert max(abs(other-obs)) < 1e-6
                if verbose:
                    print("FD free", cells, sign, t, readout, other-obs, flush=True)
                at = readout
            m.rate = 2048
        if i != 5376:
            m.advance(y, p, 2, Fraction(1, 256))
    if verbose:
        print("FD", cells, sign, "energy, charge, edge",
              m.drift, m.qerr, m.boundary, flush=True)
    assert max(m.drift, m.qerr) < 1e-5 and m.boundary < 1e-7
    return rows


def boxes(series, error):
    out = []
    for a, b in zip(series, series[1:]):
        out.append(tuple((min(x, y)-r-error, max(x, y)+r+error)
                         for x, y, r in zip(a, b, (80000, 80000, 3760000))))
    return out


def candidates(left, right):
    # If [a,b] overlaps [x,y], then x is at most b
    # and at least a minus the maximum interval length.
    right = sorted(right)
    indices = [r[0] for r, _, _ in right]
    width = max(b-a for (a, b), _, _ in right)
    for (a, b), (c, d), k in left:
        start = bisect_left(indices, a-width)
        stop = bisect_right(indices, b)
        if any(y >= a and u <= d and v >= c for (_, y), (u, v), _ in right[start:stop]):
            yield k


def tied(series):
    def convert(v):
        return (
            Fraction(v*65536, SCALE)+Fraction(1, 2)) // 1

    return [((convert(a), convert(b)), (k, k)) for a, b, k in series[::2]]


def result(pairs):
    counts = tuple(len(v) for v in pairs)
    if not all(counts):
        assert counts == (0, 0)
        return (0,)*9
    endpoints = tuple((min(a for a, b in k), max(b for a, b in k)) for k in pairs)
    plus, minus = endpoints
    gap, sign, center = max((top[0]-bottom[1], r, top[0]+bottom[1])
                            for top, bottom, r in ((plus, minus, 1), (minus, plus, -1)))
    return (*counts, *plus, *minus, sign, center, gap)


def controls(rows, case):
    p = [row[1:4] for row in rows if case or row[0] >= 14.5*2048]
    m = [row[4:7] for row in rows if case or row[0] <= 13.75*2048]
    assert all(len(row) == 7 for row in rows)
    for mode in (1, 2):
        for e in (10**4, 2*10**7):
            a, b = boxes(p, e), boxes(m, e)
            if mode == 1:
                matches = [[x[-1] for x in group] for group in (a, b)]
            else:
                matches = [list(candidates(a, b)), list(candidates(b, a))]
            yield (case, mode, e, *result(matches))
    a, b = tied(p), tied(m)
    common = set(dict(a)) & set(dict(b))
    assert (154276, -137322) in common
    pairs = [[k for key, k in group if key in common] for group in (a, b)]
    yield (case, 3, 0, *result(pairs))


def rows(name, header):
    with (ROOT/name).open(newline="") as f:
        data = csv.reader(f)
        assert next(data) == header.split()
        return [tuple(map(int, line)) for line in data]


def check():
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    samples = rows("tests.csv", "t Aplus Bplus kplus Aminus Bminus kminus")
    assert [line[0] for line in samples] == list(range(26368, 31745))
    scores = rows("controls.csv",
                  "case test error plus minus pmin pmax mmin mmax direction sum twice")
    assert scores == [rec for case in (0, 1) for rec in controls(samples, case)]
    data = np.array(samples)[:, 1:]/SCALE
    assert data[:, ::3].max() < 2.48
    upper = Fraction(2482, 1000)/(1-Fraction(9, 4096))
    assert upper < Fraction(5, 2)
    assert Fraction(250, 8*2048**2) < Fraction(8, 10**6)
    assert Fraction(12600, 8*2048**2) < Fraction(376, 10**6)
    for i, sign in enumerate((1, -1)):
        x, y = [np.array(trace(sign, *grid, details)) for grid in ((16, 128), (24, 256))]
        ref = data[:, 3*i:3*i+3]
        errs = [np.max(abs(diff)) for diff in (x-y, x-ref, y-ref)]
        if details:
            print("differences", sign, errs)
        assert max(errs) < 1e-6
    print("573 verified", len(samples), "nodes and", len(scores), "thresholds")


if __name__ == "__main__":
    check()
