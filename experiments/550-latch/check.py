"""550. Fixed-grid integration in growing coordinates with polynomial defects."""

import argparse
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
B = 2**300


def grid(x):
    return x*B//1


def exp(x):
    assert abs(x) <= 2
    t = grid(x)
    term = total = B
    for j in range(1, 121):
        term = term*t//(j*B)
        total += term
    return Q(total, B)


PI = Q(grid(4*sum(Q((-1)**i, (2*i+1)*d**(2*i+1))
                   for d in (2, 3) for i in range(210))), B)
R = Q(5, 2)
F = exp(-PI*R/4)
LAM = Q(isqrt(17*B*B)-B, 4*B)
A = LAM+Q(".5")


def margins():
    lo, hi = Q("3.1415"), Q("3.1416")
    assert lo < PI < hi and 2*2**121*B < factorial(121)
    assert Q(".78") < LAM < Q(".781")
    assert Q(".14") < F < Q(".141")
    U = 4100
    min_k = (1-Q("1.5")/U)**2
    max_k = (3+Q("21.5")/U)**2
    assert Q(".999") < min_k < max_k < Q("9.04")
    slope = Q(1989900, 4110)
    assert 484 < slope < slope*(1+Q(10, U)) < 486
    assert Q(".99")*484 > 479 and Q(".99")*486 < 482
    halfgap = lo*479*24/(18*(1+Q(6, U))**4)
    assert halfgap > 1980
    assert hi*482/(3*U) < Q(".124") and exp(Q("1.281")*Q(".124")) < Q("1.18")
    h = Q(1, U**2)
    assert lo*479/(max_k+Q(".35")*h) > 166
    assert hi*482/(min_k-Q(".35")*h) < 1520
    assert 1520+17*Q(1, U) < 1530 and 166-16*Q(1, U) > 165
    assert lo*Q("4.84")/(max_k+Q(".25")*h) > Q("1.67")
    assert hi*Q("4.86")/(min_k-Q(".25")*h) < 16
    assert Q("1.67") > (Q(2, 1)/min_k+11)/U
    assert (hi/(min_k-Q(".25")*h)+2/min_k+
            Q("8.84")/(min_k*(U-Q("1.5")))+10 < 16)
    assert Q("3.15")/(2*min_k)+16*LAM+200/(1-100*h) < 216
    assert A*1980-216 > 2300
    assert F*exp(Q("-.01"))*(1-100*h)/10 > Q(".0136")
    assert F*exp(Q(".06"))*(1+100*h)/10 < Q(".0151")
    assert Q(".0151")*Q("1.18") < Q(".018")
    assert Q(".0136")*(2300-2300**2*h/2) > 31
    t = Q(1550, U)
    assert t < Q(".38") and exp(LAM*t) < Q("1.35")
    force = Q(".046")**3*t**4/4
    assert Q("1.35")*(Q(".0331")+force) < Q(".046")
    assert Q("1.35")*(Q(".0151")+force) < Q(".021")
    assert Q(".025") < Q(".001")*165*U
    assert Q("1.35")*Q(".022")**3*Q(1530, U)**4/4 < 2*h
    assert Q(".022")*1530 < 34 and 34+Q(".046")*16 < 35
    assert Q(35**3, U) < 20*LAM
    assert exp(-A*t) > Q(".61")
    assert Q("1.35")*Q(".046")**3*t**5*U/20 < Q(".001")
    assert Q(".0136")*164*Q(".61")-Q(".018")*16*Q("1.35")-Q(".001") > Q(".9")
    assert Q(34, U) < Q(".01") and (Q(".046")+A*Q(34, U))**2/2 < Q(".002")
    assert Q(".93")**2 < 1-Q(".5")**2/2
    assert Q(".93")*(Q(".5")**2-Q(".01")**2)/4 > Q(".002")


def multiply(x, y):
    result = [0]*(len(x)+len(y)-1)
    for i, t in enumerate(x):
        for j, u in enumerate(y):
            result[i+j] += t*u
    return result


def evolve(state, duration, area=0):
    # Polynomial in scaled segment time s, using z=v+a*u.
    assert 0 < duration < Q(".38")
    d, f, lam, a = map(grid, (duration, area, LAM, A))
    y, w = [state[0]], [state[1]]
    b2, b3 = B**2, B**3
    tmp = []
    for i in range(40):
        tmp.append(sum(y[j]*y[i-j] for j in range(i+1)))
        nonlinear = sum(y[i-j]*tmp[j] for j in range(i+1))
        v = B*w[i]-a*y[i]
        z = d*(lam*B*w[i]-nonlinear)+(f*b3 if i == 0 else 0)
        y.append(d*v//((i+1)*b2))
        w.append(z//((i+1)*b3))
    assert 10*max(sum(map(abs, y)), sum(map(abs, w))) < B
    cube = multiply(y, multiply(y, y))
    n = len(cube)
    y.extend([0]*(n+1-len(y)))
    w.extend([0]*(n+1-len(w)))
    ry = rw = 0
    for i, c in enumerate(cube):
        ry += abs((i+1)*b2*y[i+1]-d*(B*w[i]-a*y[i]))
        rw += abs((i+1)*b3*w[i+1]-d*(lam*B*w[i]-c)-(f*b3 if i == 0 else 0))
    assert 10**40*ry < b3 and 10**40*rw < B*b3
    return sum(y), sum(w)


def show(state, U):
    # Guard the floor against accumulated solver and parameter errors.
    result = []
    for value, scale in zip(state, (U, U*U)):
        assert scale <= 10**14
        low, high = ((value*10**37+direction*B)*scale*10**6//(B*10**37)
                     for direction in (-1, 1))
        assert low == high
        result.append(low)
    return tuple(result)


def above(a, b):
    assert abs(a-b) > Q(1, 10**59)
    return a > b


def compute(j, c, rho, zeta, control):
    power = 3**(j-1)
    U = 4110*power-10
    root = U+(4+2*c) if abs(c) < 2 else (U+4 if c < 0 else 3*U+16)
    n = 5*(root**2//2)*(3 if abs(c) < 2 else 1)
    m, L = 1989900*power, 1970001*power
    k = n/R
    assert k.denominator == 1 and n % 2 == 0
    noise = Q(B, n*isqrt(n*B*B))
    assert 2/k**2 < noise/10
    def marker(step):
        return F*exp(-PI*step/(2*k))
    b1 = marker(1)+Q(9*rho, 10)*noise
    pilot = marker(L)-Q(9*rho, 10)*noise
    assert above(b1, F*exp(-PI/(2*U**2)))
    assert above(F*exp(-PI/(2*(3*U+20)**2)), b1)
    left = PI*L/(3*(U+2)**2+Q(".04"))
    right = PI*L/(3*(U+6)**2-Q(".04"))
    need = int(above(pilot, F*exp(-right/2)))-int(above(F*exp(-left/2), pilot))
    assert need == (c > 0)-(c < 0)
    h = Q(1, U**2)
    delay1 = (6+zeta*3)*h
    delay2 = (6-zeta*3)*h
    assert 2/k < min(delay1, delay2) <= max(delay1, delay2) < 10*h
    tm = m*PI/k
    t1 = PI/k+delay1
    t2 = L*PI/k+delay2
    if control == 2:
        t2 = t1+(t2-t1)*(Q(1, 2) if c < 0 else 2)
    gain = exp(A*(left+right)/2) if control != 1 else 1
    state = evolve((0, 0), h, b1*(100*h*zeta-1)/10)
    state = evolve(state, t2-t1-h)
    state = evolve(state, h, gain*pilot*(1+100*h*zeta)/10)
    early = show(state, U)
    if control:
        sign = -1 if control == 1 else -c
        assert sign*early[1] > 1
        return j, c, control, n, need, *early
    assert t2+h < tm
    late = show(evolve(state, tm-t2-h), U)
    for y, w in (early, late):
        assert -U*100000 < y < 0
        if need:
            assert need*w > 20*10**6
        else:
            assert (w > 1 if zeta >= 0 else w < -1)
    return j, c, rho, zeta, n, m, L, need, *early, *late


def verify(filename, columns, expected, size, verbose):
    with (ROOT/filename).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == columns.split()
        data = [tuple(map(int, row)) for row in reader]
    assert len(data) == len(expected) == size
    for actual, truth in zip(data, expected):
        assert actual == truth, (actual, truth)
        if verbose:
            print(filename, *truth)
    print("550", filename, len(data), "rows and all polynomial defects checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    labels = [1, 2, 5, 8]
    fields = "j case rho zeta n m L need u z late_u late_z"
    tests = [compute(j, c, rho, zeta, 0) for j in labels for c in [-2, -1, 0, 1, 2]
             for rho in [-1, 0, 1] for zeta in [-1, 0, 1]]
    verify("tests.csv", fields, tests, 180, args.details)
    trials = [compute(j, c, 0, 0, mode) for j in labels for c in [-1, 1] for mode in [1, 2]]
    verify("controls.csv", "j case mode n need u z", trials, 16, args.details)
