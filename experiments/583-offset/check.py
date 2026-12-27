"""583. Independent field replay and exact tests of all recorded decisions."""

import argparse
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import floor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"replay573.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"573-centroid"/"check.py"
SPEC = spec_from_file_location("replay573", SOURCE)
prior = module_from_spec(SPEC)
SPEC.loader.exec_module(prior)
U = 10**12
BLIND = Q("-6.18515")


def rule(n):
    t = (Q(1, n**2)-Q(1, 30**2))/(Q(1, 54**2)-Q(1, 30**2))
    return (1-t)*Q("-6.1824")+t*Q("-6.1879")


def data(filename, labels):
    with (ROOT/filename).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == labels.split()
        records = [tuple(int(x) for x in row) for row in reader]
    assert all(len(row) == len(labels.split()) for row in records)
    return records


def launches():
    for n in (24, 30, 36, 42, 48, 54, 72):
        for i, a in enumerate((-5, 0, 3), 1):
            s = (68, 73, 66)[i-1]
            for k in range(5 if n in (30, 42) else 1):
                yield (n, i, k, a+(k == 2)-(k == 1), s+(k == 4)-(k == 3), 139-s)


def fields(case, sign, grid):
    n, _, _, a, pulse, other = case
    m = prior.Moment(*grid)
    y, p = m.begin((n, a, pulse, other, 1, sign))
    m.qerr = 0.
    m.charge = m.values(y, p)[0][2]
    m.advance(y, p, 2, 103)
    result = []
    for i in range(169):
        if i:
            m.advance(y, p, 2, Q(1, 8))
        result.append(m.read(y, p, 12.875+i/64, 2))
    assert m.boundary < 1e-7 and max(m.qerr, m.drift) < 1e-5
    return np.array(result), np.array([m.qerr, m.drift, m.boundary])


def exact(group, n, change):
    rows = [r for r in group if (r[0], r[2]) == (n, change)]
    pairs = []
    for r in rows:
        def value(a, b, k):
            return Q(k+Q("10.12")*b-Q("2.43")*a, 10**10)

        p, m = value(*r[7:10]), value(*r[10:13])
        assert (p*U, m*U) == r[-2:]
        pairs.append((p, m))
    assert len(pairs) == 507
    low = min(x for x, _ in pairs)
    high = max(y for _, y in pairs)
    counts, margins = [], []
    for cut in (rule(n), BLIND):
        counts.extend([sum(x-cut > 0 for x, _ in pairs),
                       sum(cut-y >= 0 for _, y in pairs)])
        margins.append(floor(U*min(min(x-cut, cut-y) for x, y in pairs)))
    return (n, change, *counts, sum(x > y for x, y in pairs),
            low*U, high*U, (low-high)*U, *margins)


def verify():
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    table = data("tests.csv",
                 "den base change a signal reference tick Aplus Bplus Kplus Aminus Bminus Kminus Wplus Wminus")
    checks = data("controls.csv",
                  "den change plus minus blindplus blindminus ordered low high gap margin blindmargin")
    assert len(table) == 7605 and len(checks) == 15
    keys = sorted({(case[0], case[2]) for case in launches()})
    assert checks == [exact(table, *key) for key in keys]
    diagnostics = np.zeros(6)
    changes = np.zeros((2, 5), dtype=int)
    for i, case in enumerate(launches()):
        sampled = table[169*i:169*(i+1)]
        assert [r[:7] for r in sampled] == [(*case, t) for t in range(824, 993)]
        saved = np.array([r[7:13] for r in sampled])/10**10
        cut = rule(case[0])
        target = np.array([[p > cut*U, m > cut*U, p > BLIND*U, m > BLIND*U, p > m]
                           for *_, p, m in sampled])
        answers = []
        for j, grid in enumerate(((16, 128), (24, 256))):
            p, dp = fields(case, 1, grid)
            m, dm = fields(case, -1, grid)
            diagnostics[:3] = np.maximum(diagnostics[:3], np.maximum(dp, dm))
            a, b = [x[:, 2]+10.12*x[:, 1]-2.43*x[:, 0] for x in (p, m)]
            decisions = np.column_stack((a > float(cut), b > float(cut),
                                         a > float(BLIND), b > float(BLIND), a > b))
            diff = (decisions != target).sum(axis=0)
            changes[j] += diff
            if diff.any():
                print("decision changes", case, grid, diff)
            answers.append(np.hstack((p, m)))
        x, y = answers
        errors = [np.max(abs(z)) for z in (x-saved, y-saved, x-y)]
        diagnostics[3:] = np.maximum(diagnostics[3:], errors)
        assert max(errors) < 1e-6
        if args.details:
            print("FD", case, errors, flush=True)
    print("FD charge, energy, edge, changes", diagnostics, "decisions", changes)
    print("583 verified", len(table), "trials and", len(checks), "controls")


if __name__ == "__main__":
    verify()
