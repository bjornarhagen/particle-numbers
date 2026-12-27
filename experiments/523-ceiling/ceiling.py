"""523. Integer approximations, common targets, three-face interpolation."""
import csv
from fractions import Fraction as Q
from math import factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 10**110
ERR = Q(1, 10**65)
R = Q(5, 2)


def atan(d):
    return sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(90))


PI = Q(floor(GRID*(16*atan(5)-4*atan(239))), GRID)
T = PI*R/2


def bounds():
    x = Q(1, 1000)  # upper bound on 1/t
    v = x*x        # upper bound on 1/m
    assert Q("3.14159") < PI-ERR < PI+ERR < Q("3.14160")
    p = Q("3.14160")
    # Counter and both counts. J >= (m/160)(1-2.5/t).
    assert 200*p*v*(1+v) < 1
    assert 2+320*x < Q("2.5")
    assert Q("2.5")+1+x < 4
    assert (1-4*x)*402 > 400
    assert 1/(402*v*v) > 10**7
    assert 8*p < 26
    # y2 < 1300/m and z2-z0 > 500/m.
    assert 800*p*v+160*p*R/(1-Q("2.5")*x) < 1300
    assert 1300*v/R < Q(".001")
    assert 1-Q(".001")**2/2 > Q(".999")
    assert Q(".999")*160*(PI-ERR) > 500
    # s(z)=(1-z^2)^(-1/2) and its first two derivatives.
    z = Q(".001")
    assert (1-z*z)*Q("1.001")**2 > 1
    assert z*Q("1.001")**3 < Q(".002")
    assert (1+2*z*z)*Q("1.001")**5 < Q("1.01")
    # Costs of independent perturbations through divided differences.
    assert 2000*402*Q("1.001") < 810000
    assert 26*Q("1.001")+810000*x**5 < 27
    assert 26*Q(".002")+2*810000*(1+x)*x**2/500 < Q(".06")
    assert 26*Q("1.01")/2+4*810000*(1+x)/500**2 < 27
    assert 27+Q(".06")*z+27*z*z < 28
    assert Q(".06")+54*z < Q(".12")
    assert 28+Q(".06")+Q("13.5") < 42
    assert 42*x*Q("1.2")**4 < Q(".088")
    y = Q(".088")
    assert y+7*y*y+6*y**3+y**4 < Q(".25")
    # Selection and face signs for the true peak heights.
    kc = 402*v*v
    assert 6*402*x**3 < 2*(PI-ERR)
    assert 2*Q("1.875")+2000*v < 4
    assert 4/(1-kc/4) < 5
    assert T+1300*v+5*kc**2+2*kc < 4
    assert 2*Q(".43")*(1300+5*402**2*v**3) < 1119
    assert 2*7487+Q("1.25") < 14976
    assert 14976*402*v+1119 < 2000


def choose(t, q):
    m = t*t
    for h in range(1, t+1):
        u, r = divmod(h*q, m)
        if r > m-r:
            u += 1
            r = m-r
        if r < t:
            if u in (0, h):
                return t+1, 1 if u == 0 else t
            return h, u
    raise AssertionError("pigeonhole step")


def legs(t, q):
    m = t*t
    h, u = choose(t, q)
    d = m//h
    assert 0 < u < h <= t+1
    change = max(abs(length*a-b) for length in (d, d+1)
                 for a, b in ((u, q), (h-u, m-q)))
    assert change < t
    return h, u, d, change


def height(y):
    z = -(T+y)/2
    assert -2 < z < 0 and 2**131*GRID < factorial(131)
    term = acc = GRID
    for i in range(1, 131):
        term = floor(term*z/i)
        acc += term
    a = (Q(acc, GRID)-ERR)*10**40
    assert floor(a) == floor(a+2*ERR*10**40)
    return floor(a)


def rows():
    for t in (1000, 2000, 10000, 10**6):
        m = t*t
        gold = (isqrt(5*m*m)-m)//2
        for q in (1, t-1, t, t+1, m//3, m//2, gold, m-1):
            h, u, d, change = legs(t, q)
            W = h*(d+1)
            J = 2*((t-1)*m*m//(320*t*W))
            y0, L = 800*PI/(m*m), PI*R/J
            shifts = (y0, y0+L*u/h, y0+L)
            assert shifts[-1] < Q(1300, m)
            counts = []
            for j in (d, d+1):
                n = J*j*h
                k = n/R
                assert n % 2 == 0 and Q(m*m, 402) < k < Q(m*m, 400)
                delta = 2*PI-k*y0
                assert 2*PI/t <= delta < Q(26, t)
                for y, index in zip(shifts, (2, 2+j*u, 2+j*h)):
                    assert k*y+delta == index*PI
                counts.append(n)
            assert counts[0] < counts[1]
            yield (t, q, h, u, d, J, *counts, change, *map(height, shifts))


def controls():
    for t in range(2, 46):
        values = [legs(t, q) for q in range(1, t*t)]
        edge = sum(v[0] == t+1 for v in values)
        yield (t, len(values), len(values)-edge, edge, max(v[-1] for v in values))


def write(name, fields, data):
    with (HERE/name).open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(fields.split())
        table.writerows(data)
    print(name, len(data), "rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    bounds()
    write("tests.csv", "t q h u d J n0 n1 max_change b0 b1 b2", list(rows()))
    write("controls.csv", "t splits ordinary edge max_change", list(controls()))
