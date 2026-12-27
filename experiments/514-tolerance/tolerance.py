"""514. Rational bounds on the limiting quarter-lap noise budget."""
import csv
from fractions import Fraction as Q
from math import factorial, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = Q(5, 2)
GRID = 10**120
TINY = Q(1, 10**60)
SCALE = 10**12


def arc(n):
    return sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(96))


def constants():
    # Machin formula. Alternating tails cost less than one grid unit.
    pi = Q(floor(GRID*(16*arc(5)-4*arc(239))), GRID)
    assert 20*GRID < 5**193
    time = pi*R/2
    assert time < 4 and 2**131*GRID < factorial(131)
    # The exponential costs under 130 exp(2)+10 grid units including
    # rounding and the errors in time and truncation.
    total = term = GRID
    for j in range(1, 131):
        term = floor(-term*time/(2*j))
        total += term
    return pi, time, Q(total, GRID)


PI, T, F = constants()
C = 3*PI/80
KAPPA = 1+5*(1-F)/16-(-1+17*T/32-3*(1-F)/4)/2+Q(1, 16)


def certificate():
    b, t, r = map(Q, ("2.52", "1.96", ".17"))
    lam, u, v = map(Q, ("1.18", "1.34", ".5488"))
    assert b < T-TINY
    assert b == lam+u
    assert b**2/2 == u*t+v
    assert b**3/3 == u*t*t+2*v*r

    def kernel(x):
        return (b-x)**3/6-u*max(t-x, 0)**2/2-v*max(r-x, 0)

    def derivative(x, before):
        return -(b-x)**2/2+u*max(t-x, 0)+v*before

    # On each piece the Bernstein coefficients of a cubic follow
    # from its endpoint values and inward first derivatives.
    knots = [Q(0), r, Q(".217"), Q(".218"), Q("1.224"), Q("1.225"), t, b]
    area = 0
    for a, z in zip(knots, knots[1:]):
        width = z-a
        p, q = kernel(a), kernel(z)
        ctrl = [p, p+width*derivative(a, z <= r)/3,
                q-width*derivative(z, z <= r)/3, q]
        area += width*sum(map(abs, ctrl))/4
    assert area < Q(".069")
    assert 36*Q(".2")**4*Q(17, 32)*Q(".05") < Q(".04")**2
    return lam*Q(".30")-v/4-Q(".29")*Q(".069")-PI/16-Q(".000002")


def check_finite():
    # Error term in the corrected measured return from 510.
    k = 4*10**6
    assert Q(".1178") < C-TINY < C+TINY < Q(".11781")
    assert Q(".14036") < F-TINY < F+TINY < Q(".14037")
    assert T+Q("7.4")/k < 4
    assert Q("2.855")/(1-Q("2.855")/k) < 3
    assert 7486+3*Q(".118") < 7700-213
    assert Q("1.875")+Q(".118") < 2
    extra = Q("1.001")*Q("2.86")**3/6+Q("2.87")*2
    extra += Q(".43")*Q("5.71")+7*Q("5.73")/2
    assert extra < 33
    assert PI/8+2*C+TINY < 1
    assert PI/2-Q(1, k)-TINY > Q("1.57079")
    # (1-2/(pi*k))^-2 <= 1+2/k for all these k.
    assert 2-4/(PI-TINY)-8/((PI-TINY)*k) > 0
    assert 4*(2*C-180)/(PI+TINY)+Q("5.71")/4 < 0
    assert 3+Q("1.83")*Q(".236") < Q("2.2")*Q("1.57079")
    assert Q("2.2")*PI/k+Q(20, k*k)+TINY < Q(".000002")
    # Uniform negative examples. Derivative bounds on exp(i psi).
    p = Q(5, 16)*2/R
    q, a, b = [p*(2/R)**j for j in (1, 2, 3)]
    assert p == Q(1, 4)
    assert p**4+q*q < p*p
    assert (3*p*q)**2+(a+p**3)**2 < p*p
    assert Q(4, 27) < Q(".4")**2
    assert max(p**4+4*p*a, 3*q*q)**2+(b+6*p*p*q*Q(".4"))**2 < p*p
    assert (PI/2+TINY)/(1-Q(".25")/k) < Q("1.58")
    assert Q("1.001")*7486+20 < 7600
    assert (Q("1.6")+Q(".64")/k)*(C+TINY+Q(7600, k)) < 100
    assert (F+TINY)*R*R*(C+TINY+Q(7700, k)) < Q(".106")


def lower(x, scale=SCALE):
    a = floor((x-TINY)*scale)
    assert a == floor((x+TINY)*scale)
    return a


def upper(x):
    return -lower(-x)


def noise(m, slack):
    lim = F*R*R*C
    diff = F*R**3*7700/m
    return (m, lower(lim-diff), lower(lim), upper(lim), upper(lim+diff),
            lower(slack))


def controls(n):
    assert n % 2 == 1
    k = n/R
    reports = []
    for x in (PI/2, -PI/2):
        witnesses = []
        for s in (0, 1):
            D = Q(1-2*s, 4)
            level = KAPPA+x*x/8-x*(2*s/R+D)/2
            witnesses.append(F*(1+x/(2*k)+level/(k*k)))
        assert abs(witnesses[0]-witnesses[1])*k*k/2 == F*C
        reports.append(sum(witnesses)/2)
    assert reports[0]-TINY > F > reports[1]+TINY
    bounds = [(R+2*s/k)**2*F*(C+7600/k) for s in (0, 1)]
    return (n, *(lower(h, 10**40) for h in reports), *map(upper, bounds))


def write(name, labels, rows):
    with (HERE/name).open("w", newline="") as out:
        stream = csv.writer(out, lineterminator="\n")
        stream.writerow(labels.split())
        stream.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check_finite()
    slack = certificate()
    floors = [10**i for i in (7, 9, 11, 13)]
    write("tests.csv", "floor lower limit_lo limit_hi upper slack",
          [noise(m, slack) for m in floors])
    write("controls.csv", "n h l cost0 cost2", [controls(m+1) for m in floors])
