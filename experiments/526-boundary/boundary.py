"""Test the planned counts, then a second pair with the corrected residual."""

import csv
from decimal import Decimal as D, getcontext
from math import floor, isqrt
from pathlib import Path

getcontext().prec = 115
HERE = Path(__file__).resolve().parent
R = D("2.5")
GUARD = D("1e-55")


def arc(d):
    return sum(D((-1)**j)/((2*j+1)*d**(2*j+1)) for j in range(86))


PI = 16*arc(5)-4*arc(239)
T = 5*PI/4
F = (-T/2).exp()


def cut(x):
    i = floor(x)
    assert x-i > GUARD and i+1-x > GUARD
    return i


def positive(x):
    assert abs(x) > GUARD
    return x > 0



SETUPS = ((10000150, 10036838, (1000, 1045, 1090)),
          (10000396, 10037086, (1030, 1045, 1090)))
OFFSETS = ((0, 0), (272, 273), (40067, 40214))


def evaluate(n, N, d):
    k, K = n/R, N/R
    shift = D(d)/10**6
    alpha = PI*(2*(1-D(n)/N)-shift)
    assert D(".016") < alpha < D(".023")
    small, large = n*D(n).sqrt(), N*D(N).sqrt()
    shared, cost, lower = [], [], []
    for u, U in OFFSETS:
        y = (PI*(2+u)-alpha)/k
        Y = PI*(2+U)/K
        assert abs(k*(y-Y)/PI-(shift+u-D(U)*n/N)) < GUARD
        assert max(y, Y) < D(".032")
        A, B = F*(-y/2).exp(), F*(-Y/2).exp()
        b = F*(-(y+Y)/4).exp()
        assert positive(F-b)
        beta = alpha*y**2/(2*R*R*(k-D(".25")))
        a, c = 2/k**2+beta/2, 2/K**2
        cost.append(max(small*(abs(b-A)+a), large*(abs(b-B)+c)))
        lower.append((abs(A-B)-a-c)/(1/small+1/large))
        shared.append(b)
    m = cut(20*(PI/(1-shared[0]/F)).sqrt())
    q = isqrt(m)
    return (n, N, d, m, q), shared, cost, lower


def tests():
    for n, N, values in SETUPS:
        for d in values:
            info, b, costs, lower = evaluate(n, N, d)
            ok = info[3:] == (40068, 200) and positive(1-max(costs))
            if not ok:
                print("failed common reports", n, N, d, "last peak lower bound",
                      cut(lower[-1]*10**9), "billionths")
            yield (*info, *(cut(y*10**30) for y in b),
                   *(-cut(-x*10**9) for x in costs), int(ok))


def controls():
    for n, N, _ in SETUPS:
        for d in (0, 900, 1200, 2090):
            info, _, _, lower = evaluate(n, N, d)
            yield (*info, *(cut(x*10**9) for x in lower), int(positive(max(lower)-1)))


def write(name, cols, rows):
    with (HERE/name).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(cols.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    for n, N, _ in SETUPS:
        print("counts", n, N, "residual", 147*n-(N-n)*40067)
    rows = list(tests())
    write("tests.csv", "n N d m q b0 b1 b2 cost0 cost1 cost2 shared", rows)
    print("shares for planned and corrected pairs", sum(r[-1] for r in rows[:3]),
          sum(r[-1] for r in rows[3:]))
    extra = list(controls())
    write("controls.csv", "n N d m q lower0 lower1 lower2 blocked", extra)
    print("blocked", sum(r[-1] for r in extra))
