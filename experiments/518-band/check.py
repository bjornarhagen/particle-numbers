"""518. Explicit Fourier solution, power-polynomial boxes, marker checks."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def arc(d):
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(70))


PI = Q(((4*arc(2)+4*arc(3))*10**36)//1, 10**36)


def check_cell(i, row):
    assert row[:2] == [5*i, 5*(i+1)]
    det, a, A, b, B, top = [Q(v, 10**6) for v in row[2:]]
    l, r = Q(i, 20000), Q(i+1, 20000)
    sinc = 1-r*r/6
    low, high = l*sinc, r
    w, W = 1-r*r/2, 1-l*l/2+l**4/24
    p, P = Q(1, 2)+low*low, Q(1, 2)+high*high
    assert 0 < det <= w**5/3
    # B minus 2.5u after exact elimination of the two Fourier equations.
    h = 9*sinc/(8*W**4)+6*p/(5*W**5)
    H = 9/(8*w**4)+6*P/(5*w**5)
    assert Q("1.70") <= b <= h+5*low/2 <= H+5*high/2 <= B <= Q("1.77")
    assert Q("7.49") <= a <= Q(15, 2)+low*(h-Q(".5"))/P
    assert Q(15, 2)+high*(H-sinc/2)/p <= A <= Q("7.53")
    # Both coefficients of the squared terms are negative.
    assert 1+r/2+(1+low)**2*(A-b-10) <= top < 0
    assert -sinc+r/2+(1-high)**2*(A+B-10) <= top
    assert Q(".5")-r*(10+B) > Q(".41")
    assert 2*Q(".41") > (1+r)*r*(20+B)


def diff(poly):
    return [j*v for j, v in enumerate(poly) if j]


def transform(poly, sign):
    return [sign*j*j*v+(j+1)*(j+2)*z
            for j, (v, z) in enumerate(zip(poly, poly[2:]+[0, 0]))]


def check_launch():
    # Power coefficients for x over 16 angle cells of width .0005.
    # Use the verified global ranges 7.49..7.53 and 1.70..1.77.
    assert 1-Q(".008")**2/6 > Q(".99998")
    assert Q(".25")-Q(".008")**2*(Q(".5")+Q(".008")*Q("7.53")) > Q(".24996")
    n = 500
    for i in range(16):
        l, r = Q(i, 2000), Q(i+1, 2000)
        a, A = Q(".5")+l*Q("7.49"), Q(".5")+r*Q("7.53")
        bounds = [(Q(".24996"), Q(".25")),
                  (2*a*l*Q(".99998")-Q("1.77")*r**3, 2*A*r),
                  (-A, -a+Q("3.54")*r*r+10*r**3),
                  (-r*(Q("1.77")+20*r), -Q("1.70")*l),
                  (10*l, 10*r)]
        P = [(v+w)/2 for v, w in bounds]
        radius = [(w-v)/2 for v, w in bounds]
        assert min(radius) >= 0
        J = transform(P, -1)
        width = transform(radius, 1)

        def pack(q, error):
            extra = sum(error)+sum(j*abs(v) for j, v in enumerate(q))/n
            return q, extra

        boxes = [pack(x, y) for x, y in ((P, radius), (diff(P), diff(radius)),
                                          (J, width), (diff(J), diff(width)))]
        for j in range(n):
            z = Q(2*j+1-n, n)
            upper = 1-max(0, abs(z)-Q(1, n))**2
            sine = Q(1+isqrt((upper*10**14)//1), 10**7)
            values = []
            for poly, error in boxes:
                total = Q(0)
                for coef in reversed(poly):
                    total = total*z+coef
                values.append(abs(total)+error)
            p = min(Q(".25"), values[0])
            v = values[1]*2*sine/5
            u = values[2]*4/25
            y = values[3]*8*sine/125
            assert p**4+v**2 < Q(1, 16)
            assert (3*p*v)**2+(u+p**3)**2 < Q(1, 16)
            assert (p**4+4*p*u+3*v*v)**2+(y+6*p*p*v)**2 < Q(1, 16)


def units(x):
    v = (x*10**12)//1
    assert v+Q(1, 10**12) < x*10**12 < v+1-Q(1, 10**12)
    return v


def controls():
    T = 5*PI/4
    assert T+Q(".018875") < Q("3.948")
    assert T-Q(".018875") > Q("3.895")
    assert (PI/2+PI/10**7)/(1-Q(1, 16*10**6)) < Q("1.58")
    assert PI*Q(".075")*Q(".4") < 1
    assert (3*PI/80+Q(7601, 4*10**6))*2 < 99
    shifts = [1000, 10000, 18750, 18865, 18870, 18875]
    assert factorial(61) > 2**62*10**30
    for i in [-j for j in reversed(shifts)]+[0]+shifts:
        shift = Q(i, 10**6)
        x = (T+shift)/2
        assert 0 < x < 2
        expo = Q(1)
        for j in range(60, 0, -1):
            expo = 1+x*expo/j
        lim = 15*PI/(64*expo)
        val = Q(20484185, 10**8)-T/20-9*abs(shift)/20
        finite = val-Q(1, 500000)
        assert (val > 0) == (abs(i) <= 18870)
        assert (finite > 0) == (abs(i) <= 18865)
        yield [i, units(finite), units(val), units(lim), -units(-lim)]


def read(name, header):
    with (ROOT/name).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == header.split()
        return [list(map(int, row)) for row in table]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    args = cli.parse_args()
    rows = read("tests.csv", "left right det A_lo A_hi B_lo B_hi endpoint")
    assert len(rows) == 151
    for i, row in enumerate(rows):
        check_cell(i, row)
    check_launch()
    data = read("controls.csv", "shift finite eventual formula_lo formula_hi")
    assert data == list(controls())
    if args.details:
        print("Extrema of rounded enclosures")
        print(*[(min(t), max(t)) for t in zip(*rows)])
        for row in data:
            print(*row)
    print("518 verified 151 angle cells, four derivative limits and 13 controls")
