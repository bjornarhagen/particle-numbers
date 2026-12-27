"""Replay with Taylor coefficients in rescaled time and pair sums of modes."""

import argparse
import csv
from collections import defaultdict
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(file, header):
    with (ROOT/file).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        return [tuple(map(int, row)) for row in rows]


def series(a, b, t, factor=1):
    out = defaultdict(int)
    for i in range(t+1):
        for j, u in a[i].items():
            for k, v in b[t-i].items():
                out[j+k] += factor*u*v
    return {k: v for k, v in out.items() if v}


def count_folds(v, p, order, step, limit):
    # Physical time is 5040 times the series variable to keep coefficients integral.
    a = [v, {j: 5040*x for j, x in p.items()}]
    b = [{-j: x for j, x in row.items()} for row in a]
    c = [{0: 3, order: 1, -order: 1}, {}]
    intensity, output = [], []
    for t in range(8):
        output.append(series(c, c, t))
        if t >= 6:
            continue
        intensity.append(series(a, b, t))
        for field, alpha, beta in ((a, 2, 16), (b, 2, 16), (c, 1, 2)):
            force = defaultdict(int, series(field, intensity, t, -beta))
            for j, x in series(field, output, t, -alpha).items():
                force[j] += x
            for j, x in field[t].items():
                force[j] += (1+(step*j)**2)*x
            factor = 5040**2//((t+1)*(t+2))
            field.append({j: factor*x for j, x in force.items() if x})
    return sum(any(abs(j) > limit for j in row) for row in output)


def expected(band, case, lam):
    modes = range(-band, band+1)
    v = {j: (j*(j+3)+2*case) % 7-3 if case else 0 for j in modes}
    p = {j: (2*j*j-j+3*case) % 5-2 if case != 1 else 0 for j in modes}
    grams = [defaultdict(int) for _ in range(4)]
    for j, k in product(modes, repeat=2):
        grams[0][j-k] -= v[j]*v[k]*j*k*lam**2
        grams[1][j-k] += p[j]*p[k]
        grams[2][j-k] += (j*v[j]*p[k]-k*v[k]*p[j])*lam
        if not case:
            grams[3][j-k] -= p[j]*p[k]*j*k*lam**2
    limit = 2*(4*band+1)+2*band
    folds = count_folds(v, p, 4*band+1, lam, limit)
    return (band, case, lam, 2*limit+1, folds,
            *(sum(x**2 for x in r.values()) for r in grams))


def verify(details):
    tests = read("tests.csv", "B c lambda sites folded X Y J2 extra")
    controls = read("controls.csv", "B K lambda actual estimate")
    cases = product(range(1, 4), range(4), range(1, 9))
    assert tests == [expected(*case) for case in cases]
    rows = []
    for b, high, lam in product(range(1, 4), range(2), range(1, 9)):
        # At K=4B the coefficient of f at K is six times that at 2K.
        x = (b*lam)**2
        rows.append((b, 4*b+high, lam, x, x if high else 7*x))
    assert controls == rows
    if details:
        print("Fold counts", sorted(set(r[4] for r in tests)))
        print("Alias mismatches", sum(r[3] != r[4] for r in controls))
    print("607 verified 96 launch records and 48 band-edge controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
