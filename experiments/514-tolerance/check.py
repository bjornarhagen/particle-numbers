"""514. Recheck constants, bound the cubic by chords and locate peak centers."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRID = 1 << 400
ERR = Q(1, 10**60)


def constants():
    # atan(1/2)+atan(1/3)=pi/4, reciprocal positive exponential.
    def arc(d):
        return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(220))

    p = Q((4*GRID*(arc(2)+arc(3)))//1, GRID)
    u = total = GRID
    for j in range(1, 131):
        u = (u*p*5)//(8*j)
        total += u
    assert 2**441 > 8*GRID and factorial(131) > GRID*2**132
    # 130 floor errors, each amplified by <exp(2), and <1 unit
    # for the series tail. All constants are within 10^-115.
    return p, Q(GRID, total)


PI, F = constants()
T = 5*PI/4


def spatial():
    end, point, slope = Q(63, 25), Q(49, 25), Q(17, 100)
    b = (end**3/3-end**2*slope)/(point**2-2*point*slope)
    c = end**2/2-b*point
    a = end-b
    assert (a, b, c) == (Q(59, 50), Q(67, 50), Q(343, 625))

    def kernel(x):
        if x <= slope:
            return x*x*(a/2-x/6)
        if x <= point:
            return c*(slope-x)+x*x*(a/2-x/6)
        return (end-x)**3/6

    # |K''| <= 2.52 on each piece. Both knots lie on the .01 grid.
    area = sum(abs(kernel(Q(i, 100))) for i in range(1, 252))/100
    assert area+end**2/120000 < Q(69, 1000)
    assert Q(3, 8)**2*Q(17, 32)*Q(1, 20)*Q(4, 5)**4 < Q(1, 625)
    return Q(3, 10)*a-c/4-Q(69*29, 100000)-PI/16-Q(1, 500000)


def margins():
    k = 4000000
    assert Q("3.14159") < PI-ERR < PI+ERR < Q("3.14160")
    assert Q(".14036") < F-ERR < F+ERR < Q(".14037")
    assert Q("2.855") < 3*(1-Q("2.855")/k)
    assert 7486+3*Q(".118")+33 < 7700-180
    assert 3*Q("3.14160")/80 < Q(".118") < 2-Q("1.875")
    assert 1 > Q("3.14160")/8+Q(".236")
    # Multiply the frequency estimate by (pi/2-1/k)^2.
    # The 1/k coefficient is negative, even dropping helpful terms.
    assert 180 > Q(".15")+Q("5.71")*PI/16+ERR
    assert (3+Q("1.83")*Q(".236")) < Q("2.2")*Q("1.57")
    assert Q("2.2")*Q("3.14160")+Q(20, k) < 8
    assert Q("1.001")*7486+20 < 7600
    assert (Q(".118")+Q(7600, k))*2 < 100
    assert (Q(".118")+Q(7700, k))*Q(".14037")*Q(25, 4) < Q(".106")
    # Four derivative bounds, boxed by |cos(2 theta)|.
    assert Q(5, 16)*Q(4, 5) == Q(1, 4)
    for i in range(100):
        x = Q(i+1, 400)
        v2 = (1-Q(i, 100)**2)/25
        assert x**4+v2 < Q(1, 16)
        g = Q(16, 25)
        assert 9*x*x*v2+(g*x+x**3)**2 < Q(1, 16)
        real = max(3*v2, x**4+4*g*x*x)
        assert real**2+v2*(g+6*x*x)**2 < Q(1, 16)


def cut(x, step=12):
    v = (10**step*(x-ERR))//1
    assert v == (10**step*(x+ERR))//1
    return v


def kappa(t, envelope):
    return Q(9, 4)-17*t/64-11*envelope/16


def wave(count, amplitude, x, measured, cost):
    # Around each phase center, y=K(T-t). Exact equation is
    # y=x+amplitude*sin(.8 y/K). Bracket with linearized solutions.
    K = Q(2*count, 5)
    y = x/(1-Q(".8")*amplitude/K)
    for direction in (-1, 1):
        z = y+direction/K**2
        t = Q(".8")*z/K
        assert abs(z) < Q("1.58")
        assert direction*(z-x-amplitude*t) > abs(amplitude*t**3)/6+ERR
    # |y-actual| <= 1/K^2. The exponential error is <2/K^3
    # after its quadratic. The peak costs <7486*1.001/K^3.
    ratio = 1+y/(2*K)+y*y/(8*K*K)
    center = ratio*(1+kappa(T-y/K, F*ratio)/(K*K))
    assert Q("1.001")*7486+10 < 7510
    needed = (abs(measured-center)+7510/K**3)*F*count*count
    assert needed+ERR < cost


def rows():
    margin = spatial()
    assert margin > Q(".000438")
    lim = F*PI*Q(15, 64)
    for m in (10**7, 10**9, 10**11, 10**13):
        width = F*Q(7700*125, 8*m)
        table = (m, cut(lim-width), cut(lim), -cut(-lim),
                 -cut(-lim-width), cut(margin))
        assert table[1] < table[2] < table[3] < table[4]
        if m == 10**13:
            assert table[4]-table[1] < 10**4
        n = m+1
        k = Q(2*n, 5)
        costs = [lim+F*Q(7600*125, 8*n)]
        costs.append(costs[0]*Q(n+2, n)**2)
        assert max(costs)+ERR < lim+width
        reports = []
        for x in (PI/2, -PI/2):
            ratio = 1+(x*(k/2-Q(1, 5))+x*x/8+kappa(T, F))/(k*k)
            assert x*(ratio-1) > ERR
            wave(n, Q(-5, 16), x, ratio, costs[0])
            wave(n+2, Q(5, 16), x, ratio, costs[1])
            reports.append(cut(F*ratio, 40))
        control = (n, *reports, *(-cut(-c) for c in costs))
        yield table, control


def verify(filename, labels, expected, details):
    with (ROOT/filename).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == labels.split()
        records = [tuple(map(int, r)) for r in reader]
    assert len(records) == len(expected) == 4
    for record, calc in zip(records, expected):
        assert record == calc, (record, calc)
        if details:
            print(filename, *record)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    args = cli.parse_args()
    margins()
    tests, controls = zip(*rows())
    verify("tests.csv", "floor lower limit_lo limit_hi upper slack", tests, args.details)
    verify("controls.csv", "n h l cost0 cost2", controls, args.details)
    print("514 verified four noise intervals and four same-parity collisions")
