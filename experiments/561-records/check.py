"""Independent formulas, including a random phase flip instead of Z branches."""

import argparse
import csv
from decimal import Decimal, getcontext
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent
getcontext().prec = 60


def power(x, n):
    return x**n if n else Decimal(1)


def tick(x):
    return round(x*10**10)


def predictions(m, R):
    r = Decimal(R)/100
    V = r**m
    purity = (1+V*V)/2
    D = (1-V*V).sqrt()
    # X measurement on each unprocessed detector.
    good = (1+(1-r*r).sqrt())/2
    tests = []
    for k in range(m+1):
        overlap = power(r, k)
        d = (1-overlap**2).sqrt()
        correct = error = even = odd = Decimal(0)
        for w in range(k+1):
            ways = comb(k, w)
            x = ways*power(good, k-w)*power(1-good, w)
            z = ways*power((1+r)/2, k-w)*power((1-r)/2, w)
            if 2*w < k:
                correct += x
            if 2*w > k:
                error += x
            if w % 2:
                odd += z
            else:
                even += z
        majority = correct-error
        if 0 < R < 100 and k >= 2:
            assert majority < d
        else:
            assert abs(majority-d) < Decimal("1e-45")
        assert even == (1+overlap)/2 and odd == 1-even
        residual = power(r, m-k)
        plus = even*residual
        minus = -odd*residual
        assert plus+minus == V and plus-minus == residual
        spread = D if k == m else 0
        values = (V, purity, d, majority, residual, even, plus, minus, plus-minus, spread)
        tests.append((m, R, k, *map(tick, values)))

    # After the controlled NOTs, all-X words have conditional weights
    # [1 ± (-1)^w D] / 2^m. Sum all words under the parity decision.
    parity = Decimal(0)
    for w in range(m+1):
        sign = (-1)**w
        p, q = (1+sign*D)/2**m, (1-sign*D)/2**m
        parity += sign*comb(m, w)*(p-q)/2
    assert abs(parity-D) < Decimal("1e-45")

    # Unread Z = a fair mixture of identity and Z. In the flipped
    # branch inverse gates undo the *other* path's rotations.
    sine2 = 1-r*r
    flipped = sum(comb(m, j)*(-1)**j*power(sine2, j)*power(r, 2*(m-j))
                  for j in range(m+1))
    assert flipped == (2*r*r-1)**m
    back = (1+flipped)/2
    launch = (1+power(r, 2*m))/2
    if R == 0:
        assert back == (m % 2 == 0) and launch == Decimal(".5")
    measures = (D, parity, 1, 1, 0, V, back, launch)
    return tests, (m, R, *map(tick, measures))


def verify(name, keys, columns, expected):
    with (ROOT/name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == columns.split()
        saved = [tuple(map(int, row)) for row in rows]
    worst = 0
    for row, target in zip(saved, expected, strict=True):
        assert row[:keys] == target[:keys], (row, target)
        for a, b in zip(row[keys:], target[keys:], strict=True):
            worst = max(worst, abs(a-b))
            assert abs(a-b) <= 1, (row, target)
    print(name, len(saved), "max last-place difference", worst)


def check(details):
    tests, controls = [], []
    for m in (*range(1, 6), 8):
        for R in (0, 60, 80, 95, 100):
            data, row = predictions(m, R)
            tests.extend(data)
            controls.append(row)
            if details:
                print("m, r, V, D, majority, return, joint", m, R/100,
                      *(v/1e10 for v in (data[-1][3], *data[-1][5:7], *row[-2:])))
    assert len(tests) == 145 and len(controls) == 30
    verify("tests.csv", 3, "m R k V purity D majority undo even plus minus corrected spread", tests)
    verify("controls.csv", 2, "m R first parity one clean lost V back launch", controls)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
