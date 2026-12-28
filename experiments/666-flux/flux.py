"""Exact stationary top mass, first activation costs and parity cutoffs."""

import csv
from fractions import Fraction as F
from math import floor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RATES = (F(0), F(1, 50), F(3, 100), F(1, 10), F(3, 25), F(1, 8),
         F(7, 50), F(3, 20), F(4, 25), F(1, 6))
EXPONENTS = (0, 1, 2, 3, 4, 5, 6, 8, 12)
SIZES = (*range(2, 11), 16, 24, 32, 48, 64)
SCALE = 10**48


def pair(x):
    return x.numerator, x.denominator


def mul(m, n):
    a, b, c, d = m
    e, f, g, h = n
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def vec(m, column):
    a, b, c, d = m
    x, y = column
    return a*x+b*y, c*x+d*y


def resolvent(m):
    """Return (I-m)^(-1)."""
    a, b, c, d = m
    det = (1-a)*(1-d)-b*c
    assert det > 0
    return (1-d)/det, b/det, c/det, (1-a)/det


def add(x, y):
    return tuple(a+b for a, b in zip(x, y, strict=True))


def scale(t, m):
    return tuple(t*x for x in m)


def stationary(m, u, p):
    step = mul(resolvent(scale(1-p, u)), scale(p, u))
    top = 1, 1
    for _ in range(m):
        top = vec(step, top)
    return top


def waiting(m, r, p, u):
    # Expected updates at level i are offset + dependence * wait_at_zero.
    # Solve out same-level holding first, then work backwards from the top.
    a, b, c, d = u
    even = a, c, b, d
    odd = 1-r-a, r-c, r-b, 1-r-d
    hold = resolvent(scale(1-p, even))
    next_step = mul(hold, scale(p, even))
    reset = mul(hold, odd)
    one = vec(hold, (1, 1))
    offset = 0, 0
    dependence = 0, 0, 0, 0
    for _ in range(m):
        offset = add(one, vec(next_step, offset))
        dependence = add(reset, mul(next_step, dependence))
    return sum(vec(resolvent(dependence), offset))/2


def hit128(m, r, size, u):
    # Forward integer masses. Drop paths once they reach level m.
    switch, den = pair(r)
    stay = den-switch
    left = [1]+[0]*(m-1)
    right = [1]+[0]*(m-1)
    total = 2
    for n in range(1, 129):
        x = [3*((size-1)*v+w) for v, w in zip(left, [0]+left[:-1], strict=True)]
        y = [2*((size-1)*v+w) for v, w in zip(right, [0]+right[:-1], strict=True)]
        x[0] += 2*size*sum(left)
        y[0] += 3*size*sum(right)
        left = [stay*a+switch*b for a, b in zip(x, y, strict=True)]
        right = [switch*a+stay*b for a, b in zip(x, y, strict=True)]
        total *= 5*size*den
        if n <= m:
            reached = total-sum(left)-sum(right)
            if n < m:
                assert reached == 0
            else:
                assert F(reached, total) == sum(stationary(m, u, F(1)))/(2*size**m)
    return F(total-sum(left)-sum(right), total)


def cutoff(m, random):
    def margin(n):
        if random:
            step = (9*SCALE-3*n, 10*n, 15*n, 4*SCALE+2*n)
        else:
            step = (3*(SCALE-n), 2*n, 3*n, 2*(SCALE-n))
        x, y = 1, 1
        for _ in range(m):
            x, y = vec(step, (x, y))
        return x-2*y

    left, right = 0, SCALE//2
    if margin(left) < 0:
        assert m == 1 and not random
        return 0
    while right-left > 1:
        mid = (left+right)//2
        if margin(mid) >= 0:
            left = mid
        else:
            right = mid
    assert margin(left) >= 0 > margin(right)
    return left


def save(filename, header, rows):
    with (ROOT/filename).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    controls = [(k, cutoff(k-1, True), cutoff(k-1, False)) for k in SIZES]
    assert controls[0][1] == SCALE//27
    rows = []
    for k, limit, _ in controls[:5]:
        for r in RATES:
            u = (3*(1-r)/5, 2*r/5, 3*r/5, 2*(1-r)/5)
            for s in EXPONENTS:
                size = 2**s
                p = F(1, size)
                a, b = stationary(k-1, u, p)
                gain = (a-2*b)/8
                assert gain <= 0 or r*SCALE < limit+1
                wait = waiting(k-1, r, p, u)
                hit = hit128(k-1, r, size, u)
                assert 0 < hit <= min(1, 64*(a+b))
                assert k-1 <= wait <= (k-1)*(F(5, 2)*size)**(k-1)
                rows.append((k, *pair(r), s, *pair(a), *pair(b), *pair(gain),
                             *pair(wait), floor(hit*10**20)))
        print("666", k, "random cutoff in 1e-48 units", limit)
    assert len(rows) == 450 and len(controls) == 14
    save("tests.csv", "k rn rd s an ad bn bd gn gd wn wd hit128", rows)
    save("controls.csv", "k random run", controls)


if __name__ == "__main__":
    main()
