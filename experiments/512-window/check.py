"""Independent replay. Squared inequalities and a second polynomial certificate."""

import argparse
import csv
from fractions import Fraction as F
from math import factorial, floor, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LAM = F(12772585, 10**7)
W = F(15394029, 10**7)
CAP = F(1366614, 4*10**7)+F(110005, 10**6)


def derivative(c, m):
    # Check sqrt(1/16-r^2) <= u without taking any square roots.
    queue = [(F(0), F(1, 4), F(0), F(1, 4))]
    while queue:
        x, y, v, w = queue.pop()
        if x+2*v**2 > F(1, 4):
            continue
        u = m-w*max(c-6*x*x, 6*y*y-c)
        assert u > 0
        t = F(1, 16)-u*u
        if t <= 0:
            continue
        # r >= max(0, A-sqrt(B)).
        a = 3*v*v-y**4
        b = 16*y*y*F(29, 50)*(F(1, 4)-v)
        if a > 0 and a*a >= b and a*a+b >= t and (a*a+b-t)**2 >= 4*a*a*b:
            continue
        assert w-v > F(1, 2**20)
        if y-x > w-v:
            mid = (x+y)/2
            queue.extend(((x, mid, v, w), (mid, y, v, w)))
        else:
            mid = (v+w)/2
            queue.extend(((x, y, v, mid), (x, y, mid, w)))


def evaluate(poly, x):
    s = F(0)
    for v in reversed(poly):
        s = s*x+v
    return s


def diff(poly):
    return [i*x for i, x in enumerate(poly) if i]


def trap(p, second, h):
    # The chord exceeds |K| up to the interpolation error from K''.
    count = 128
    step = h/count
    nodes = [abs(evaluate(p, -step*i)) for i in range(count+1)]
    upper = evaluate(list(map(abs, second)), h)
    return step*(sum(nodes)-(nodes[0]+nodes[-1])/2) + h*step**2*upper/12


def dual():
    mixes = [(F(c, 1000), F(m, 1000)) for c, m in ((135, 270), (500, 335), (2000, 673))]
    for c, m in mixes:
        derivative(c, m)
    f = df = g = cost = F(0)
    # Use powers of s-right and transfer the actual second derivative.
    for end, start, idx in [(268, 206, 0), (206, 100, 0), (100, 60, 1), (60, 0, 2),
                            (0, -20, 2), (-20, -60, 1), (-60, -128, 0)]:
        c, m = mixes[idx]
        h = F(end-start, 100)
        sign = int(end > 0)
        g += {206: W, 0: LAM}.get(end, 0)
        p = [f, df, (g+c*f)/2]
        for i in range(12):
            t = (i+1)*c*p[i+1]+(sign if i == 0 else 0)
            p.append(t/((i+1)*(i+2)*(i+3)))
        p1 = diff(p)
        p2 = diff(p1)
        p3 = diff(p2) + [0, 0]
        residual = [a-c*b for a, b in zip(p3, p1)]
        residual[0] -= sign
        cost += m*trap(p, p2, h)+h*evaluate(list(map(abs, residual)), h)/4
        f, df = evaluate(p, -h), evaluate(p1, -h)
        g = evaluate(p2, -h)-c*f
    assert cost+(abs(g)+abs(df))/4+abs(f)*F(17, 64) < CAP


pi = 4*sum(F((-1)**i, d**(2*i+1)*(2*i+1)) for d in (2, 3) for i in range(45))
span = pi*5/2
k = 4*10**6


def power(x):
    value = F(1)
    for i in range(29, 0, -1):
        value = 1+value*x/i
    return value


def spacing(t):
    scale = F(1570795, 10**6)
    return pi*(F(19, 10000)+F(2, 125)*power(t/2+F(1, 10**6)))/scale**2+F(571, 400*k)


def constants():
    # Bounds for the height conversion through T=3.98
    assert F(398, 100)+F(74, 10*k) < 4
    assert span/8 < F(".982")
    assert (3*pi/2+F(".982"))/(1-F(1, 4*k)) < F("5.71")
    assert (pi/2-F(".982"))/(1+F(1, 4*k)) > F(".58")
    assert power(F("1.990001"))+F(1, 10**20) < F("7.316")
    b = F(7600, k)+F(".016")*F("7.316")
    assert b < F(".119")
    assert pi/(2+F(1, 2*k))-2*b/k > F("1.570795")
    assert (3+F("1.83")*2*b)/F("1.570795") < F("2.2")
    assert F("2.2")*pi/k+F(20, k*k) < F(".000002")
    assert spacing(F("3.948")) < F(".15")
    assert all(m > F(".00015") for t in map(F, ("3.895", "3.948"))
               for m in bounds(t))


def bounds(t):
    # Monotonicity identifies the smaller endpoint in each column.
    a = LAM*(F(1, 5)-spacing(t))-F(1, 500000)-CAP+(F("2.68")-W)/4
    return F(".15")-spacing(t), a+t/5-(span-t)/4, a+(span-t)/5-t/4


def units(x):
    y = floor(x*10**8)
    assert x*10**8-y > F(1, 10**7) and y+1-x*10**8 > F(1, 10**7)
    return y


def tests():
    for i in range(320, 398):
        a, b = bounds(F(i, 100)), bounds(F(i+1, 100))
        row = tuple(map(units, (b[0], a[1], b[2])))
        yield (i, i+1, *row, int(min(row) > 0))


def trig(x, first):
    return sum((-1)**j*x**(2*j+first)/factorial(2*j+first) for j in range(22))


def controls():
    coeffs = (1216551769, -277703047, 68527752, -3033167, -6830557, 2037167,
              316385, 135028, -56896, -266555, 37618, 84503)
    z = sum(F(j*(-1)**(m//2), m) for m, j in zip(range(1, 24, 2), coeffs))
    beta = pi*2/(3+F(isqrt(5*10**60), 10**30))
    a = (beta/2+trig(3*beta, 1)/30)/trig(beta, 1)
    d = (a*trig(beta, 0)-trig(3*beta, 0)/10)*2/5
    assert F(".627") < a < F(".629") and F(".126") < d < F(".128")
    yield 1, int((F(".208")-F(".2"))*10**8), 1
    for i, m in enumerate((z/(16*10**8)-pi/4, d+spacing(5*beta/2)-F(".2"),
                           -bounds(F("3.98"))[0]), 2):
        yield i, units(m), int(m > 0)


def verify(name, header, data, count, details):
    with (ROOT/name).open(newline="") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, row)) for row in reader]
    assert len(rows) == len(data) == count
    for calc, row in zip(data, rows):
        assert calc == row, (calc, row)
        if details:
            print(name, *row)
    print("512", name, count, "rows and margins verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    constants()
    dual()
    verify("tests.csv", "left right slope direct reverse certified", list(tests()), 78, args.details)
    verify("controls.csv", "case margin overlap", list(controls()), 4, args.details)
