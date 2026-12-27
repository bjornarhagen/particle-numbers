"""Certify a continuous set of marker times using piecewise polynomials."""

import csv
from fractions import Fraction as Q
from math import comb, factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAMBDA, W = Q("1.2772585"), Q("1.5394029")
MIXES = {Q(".135"): Q(".27"), Q(".5"): Q(".335"), Q(2): Q(".673")}
QUARTER = Q(1, 4)
CAP = Q(".1366614")/4 + Q(".110005")


def root_upper(x):
    return Q(1+isqrt((x*10**24)//1), 10**12)


def verify_cell(x, v, h, c, limit):
    if v*v > (QUARTER-x)/2:
        return
    top = x+h
    w = root_upper(Q(".58")*(QUARTER-v))
    r = max(Q(0), 3*v*v-4*top*w-top**4)
    m = max(abs(6*x*x-c), abs(6*top*top-c))
    if root_upper(QUARTER**2-r*r) + m*(v+h) <= limit:
        return
    assert h > Q(1, 2**20)
    for i in (x, x+h/2):
        for j in (v, v+h/2):
            verify_cell(i, j, h/2, c, limit)


def integral_bound(values, length, depth=7):
    """Bernstein form on one interval, split where signs differ."""
    if depth == 0 or min(values) >= 0 or max(values) <= 0:
        return sum(map(abs, values))*length/len(values)
    left, right = [], []
    while values:
        left.append(values[0])
        right.append(values[-1])
        values = [(x+y)/2 for x, y in zip(values, values[1:])]
    return (integral_bound(left, length/2, depth-1)
            + integral_bound(right[::-1], length/2, depth-1))


def kernel():
    for c, limit in MIXES.items():
        verify_cell(Q(0), Q(0), QUARTER, c, limit)
    edges = list(map(Q, ("2.68", "2.06", "1", ".6", "0", "-.2", "-.6", "-1.28")))
    a = b = g = cost = Q(0)
    n = 16
    for i, (x, y) in enumerate(zip(edges, edges[1:])):
        if i == 1:
            g += W
        if x == 0:
            g += LAMBDA
        c = list(MIXES)[(0, 0, 1, 2, 2, 1, 0)[i]]
        h = x-y
        p = [a, b]
        for j in range(2, n+1):
            force = g if j == 2 else -int(j == 3 and x > 0)
            p.append((c*p[-2]+force)/(j*(j-1)))
        # p[j] is the coefficient of (x-s)^j. Transfer actual endpoint data.
        z = [pj*h**j for j, pj in enumerate(p)]
        a = sum(z)
        b = sum(j*t for j, t in enumerate(z))/h
        g = sum(j*(j-1)*t for j, t in enumerate(z))/h**2-c*a
        values = [sum(z[j]*comb(i, j)/comb(n, j) for j in range(i+1))
                  for i in range(n+1)]
        cost += MIXES[c]*integral_bound(values, h)
        cost += c*(abs(z[n])+abs(z[n-1]))/4
    cost += abs(a)*Q(17, 64)+(abs(b)+abs(g))/4
    assert cost < CAP
    print("Kernel and boundary cost below cap by at least", floor((CAP-cost)*10**9),
          "billionths")


def atan(d):
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(30))


PI = 16*atan(5)-4*atan(239)
S = 5*PI/2
K = 4*10**6


def exp_value(x):
    assert 0 < x < 2
    return sum(x**j/factorial(j) for j in range(31))


def e(t):
    b = Q(7600, K)+Q(".016")*exp_value(t/2+Q(".000001"))
    return PI*b/Q("1.570795")**2+Q("5.71")/(4*K)


def margin(u, t):
    assert u > Q("1.28") and S-u > Q("2.68")
    bound = CAP+(S-u-Q("2.68")+W)/4
    return u/5+LAMBDA*(Q(".2")-e(t))-Q(".000002")-bound


def quantize(x):
    # Taylor errors <10^-20, including error propagation in the controls.
    low = floor((x-Q(1, 10**16))*10**8)
    assert low == floor((x+Q(1, 10**16))*10**8)
    return low


def tests():
    for t in (Q("3.895"), Q("3.948")):
        assert min(Q(".15")-e(t), margin(t, t), margin(S-t, t)) > Q(".00015")
    for i in range(320, 398):
        ts = [Q(i, 100), Q(i+1, 100)]
        cols = [Q(".15")-e(ts[-1]), min(margin(t, t) for t in ts),
                min(margin(S-t, t) for t in ts)]
        values = list(map(quantize, cols))
        yield i, i+1, *values, int(min(values) > 0)


def controls():
    coeffs = (1216551769, -277703047, 68527752, -3033167, -6830557, 2037167,
              316385, 135028, -56896, -266555, 37618, 84503)
    z = sum(Q(5*(-1)**j*c, 8*10**9*(2*j+1)) for j, c in enumerate(coeffs))
    beta = PI*(3-Q(isqrt(5*10**52), 10**26))/2
    # Triple-angle identities avoid a second trigonometric argument.
    c, s = [sum((-1)**i*beta**(2*i+j)/factorial(2*i+j)
                for i in range(17)) for j in (0, 1)]
    a = beta/(2*s)+(4*c*c-1)/30
    slope = 2*(a*c-(4*c*c-3)*c/10)/5
    assert Q(".627") < a < Q(".629") and Q(".126") < slope < Q(".128")
    assert abs(a*s-s*(4*c*c-1)/30-beta/2) < Q(1, 10**18)
    yield 1, 800000, 1
    for j, x in enumerate((z-PI/4, slope-Q(".2")+e(5*beta/2),
                           e(Q("3.98"))-Q(".15")), 2):
        yield j, quantize(x), int(x > 0)


def write(name, columns, rows):
    with (HERE/name).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)
    print(name, len(rows), "rows,", sum(r[-1] for r in rows), "positive flags")


if __name__ == "__main__":
    kernel()
    write("tests.csv", "left right slope direct reverse certified", list(tests()))
    write("controls.csv", "case margin overlap", list(controls()))
