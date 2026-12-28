"""Challenge deterministic parity cutoffs with exact stationary weights."""

import csv
from fractions import Fraction as F
from pathlib import Path
from random import Random

ROOT = Path(__file__).resolve().parent
SIZES = (4, 5, 6, 8, 12, 16)
START, END = F(119, 1000), F(1, 6)
UNIT = 10**24


def pair(v):
    return v.numerator, v.denominator


def even(r, z):
    return (3*(1-r)*z+2*r)/(3*r*z+2*(1-r))


def constants():
    x = F(1)
    for _ in range(3):
        x = even(START, x)
    assert x > 2
    sigma = 1-2*START
    assert sigma**2 < 25*(1-sigma**2)*F(24, 100)**2
    assert (6-12*START)/(6+13*START) < F(61, 100)
    assert 1+2*F(61, 100)*F(24, 100) < even(END, 1) == F(17, 13)
    assert (12+11*START)/(6+23*START) < even(END, F(17, 13)) == F(281, 181)


def bracket(k):
    def margin(n):
        a = b = 1
        for _ in range(k-1):
            a, b = 3*(UNIT-n)*a+2*n*b, 3*n*a+2*(UNIT-n)*b
        return a-2*b

    lo, hi = 0, UNIT//2
    while hi-lo > 1:
        mid = (hi+lo)//2
        if margin(mid) < 0:
            hi = mid
        else:
            lo = mid
    assert margin(lo) >= 0 > margin(hi)
    assert START*UNIT < lo < hi < END*UNIT
    return lo, hi


def graph(k, number):
    e = list(range(1, k))+[k-1]
    o = [0]*k
    if number == 1:
        e[-1] = 0
    elif number in (2, 4):
        j = k-1-number//2
        e[j], o[j] = j, j+1
    elif number == 3:
        o[0] = k-1
    elif number == 5:
        e = list(range(k))
        o = list(range(1, k))+[0]
    elif number >= 6:
        rng = Random(673000+100*k+number)
        for i in range(k):
            rotate, extra = rng.randrange(2), rng.randrange(k)
            next_i = (i+1) % k
            e[i], o[i] = (extra, next_i) if rotate else (next_i, extra)
    return e, o


def solve(rows):
    # Fraction-free elimination. Every leading proper principal minor
    # of the irreducible balance matrix before normalization is positive.
    n = len(rows)
    prev = 1
    for i in range(n-1):
        ref = rows[i]
        pivot = ref[i]
        assert pivot > 0
        for row in rows[i+1:]:
            for j in range(i+1, n+1):
                value = pivot*row[j]-row[i]*ref[j]
                row[j], rest = divmod(value, prev)
                assert rest == 0
            row[i] = 0
        prev = pivot
    x = [F(0)]*n
    for i in reversed(range(n)):
        rhs = F(rows[i][-1])-sum(rows[i][j]*x[j] for j in range(i+1, n))
        x[i] = rhs/rows[i][i]
    return x


def weights(e, o, r):
    k = len(e)
    n = 2*k
    flip, den = pair(r)
    rows = [[0]*(n+1) for _ in range(n)]
    for i in range(n):
        rows[i][i] = 5*den
        old, s = divmod(i, k)
        for out, weight in ((e[s], 3-old), (o[s], 2+old)):
            rows[out+k*old][i] -= weight*(den-flip)
            rows[out+k*(1-old)][i] -= weight*flip
    rows[-1] = [1]*n+[2]
    x = solve(rows)
    assert min(x) > 0 and sum(x[:k]) == sum(x[k:]) == 1
    return x[:k], x[k:]


def verify(e, o, r):
    k = len(e)
    a, b = weights(e, o, r)
    tv = sum(abs(x-y) for x, y in zip(a, b, strict=True))/2
    sigma = 1-2*r
    assert tv**2 <= sigma**2/(25*(1-sigma**2)) < F(24, 100)**2
    peak = max(range(k), key=lambda i: a[i]/b[i])
    odds = a[peak]/b[peak]
    levels = [{peak}]
    while True:
        group = levels[-1]
        pred = {i for i in range(k) if e[i] in group}
        assert group-{peak} <= pred
        if pred <= group:
            break
        levels.append(group | pred)
    depth = len(levels)-1
    omitted = int(peak not in pred)

    def masses(states):
        return sum(a[i] for i in states), sum(b[i] for i in states)

    if len(group) < k:
        u, v = masses(group)
        x, y = masses({i for i in range(k) if o[i] in group})
        assert x > 0 and y > 0
        ga = (9-3*r)*a[peak]+10*r*b[peak]
        gb = 15*r*a[peak]+(4+2*r)*b[peak]
        fa = ((6-2*r)*x+15*r*y)/(6+13*r)
        fb = (10*r*x+(6+3*r)*y)/(6+13*r)
        assert ga/gb >= odds
        assert fa == u+omitted*ga/(6+13*r)
        assert fb == v+omitted*gb/(6+13*r)
        assert u/v <= fa/fb <= ((6-2*r)*odds+15*r)/(10*r*odds+6+3*r)
        if len(group) == k-1:
            assert x >= 1-u >= 1-fa and y >= 1-v >= 1-fb
            if fa > fb:
                assert 2*fb >= 1 and x-y <= tv
    if r <= END:
        bounds = [F(1)]
        for _ in range(k-1):
            bounds.append(even(r, bounds[-1]))
        for n, states in enumerate(levels):
            x, y = masses(states)
            assert x/y <= max(1, odds/2)*bounds[k-1-n]
        if bounds[-1] <= 2:
            assert odds <= 2
    else:
        assert odds < 2
    return peak, depth, len(group), omitted, *pair(odds), *pair(tv)


def save(filename, header, rows):
    with (ROOT/filename).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    constants()
    controls = [(k, *bracket(k)) for k in (*range(4, 17), 24, 32, 48, 64)]
    rows = []
    for k, lo, _ in controls:
        if k not in SIZES:
            continue
        h = lo//10**12
        rates = (START, F(h, 10**12), F(h+1, 10**12), END, F(1, 4))
        for number in range(16):
            e, o = graph(k, number)
            for arm, rate in enumerate(rates):
                result = verify(e, o, rate)
                rows.append((k, number, arm, *pair(rate), *result))
        print("673 verified through size", k, flush=True)
    assert len(rows) == 480 and len(controls) == 17
    save("controls.csv", "k lower upper", controls)
    save("tests.csv", "k graph arm rn rd peak depth size omitted num den tvn tvd", rows)


if __name__ == "__main__":
    main()
