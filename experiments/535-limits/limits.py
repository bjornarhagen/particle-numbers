"""535. Certify log lengths for a selector seeing all candidate peaks."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
S = 10**94
PAD = Q(1, 10**45)
D, R = Q(5, 8), Q(5, 2)


def arctan(d):
    assert S < 191*d**191
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(95))


def root(x):
    return Q(isqrt(x*S*S//1), S)


def exp(x):
    assert abs(x) < 2 and 8*2**136*S < factorial(136)
    t, w = S, x*S//1
    for i in range(135, 0, -1):
        t = S+w*t//(i*S)
    return Q(t, S)


def log(x):
    x = Q(x)
    assert 1 <= x <= 10
    z = (x-1)*S//(x+1)
    z2 = z*z//S
    v = 0
    for j in range(1139, 0, -2):
        v = S//j+z2*v//S
    return Q(2*v*z, S*S)


PI = Q((S*(16*arctan(5)-4*arctan(239)))//1, S)
C = PI*R/2
F = exp(-C/2)


def down(x):
    a, b = [((x+delta)*10**9)//1 for delta in (PAD, -PAD)]
    assert a == b, "rounding open"
    return a


def checks():
    assert 7*S*9**1141 < 11**1141
    assert Q(".14") < F-PAD and F+PAD < Q(".141")
    # Supremum of cosine squared times sine in absolute value.
    assert Q(4, 27) < Q(".4")**2
    a, b, g, h = [D/R*(2/R)**i for i in range(4)]
    derivatives = [(0, a), (a*a, b), (3*a*b, g+a**3),
                   (max(a**4+4*a*g, 3*b*b), h+6*a*a*b*Q(".4"))]
    for u, v in derivatives:
        assert u*u+v*v <= Q(1, 16)
    n = 10**7
    k = n/R
    t = 20*PI*R*root(n)/(n-D)
    assert C+t+2/k+PAD < 4
    assert 1+10/k+k/root(n**3)+PAD < 2
    assert 2/k**2+PAD < 1/root(n**3)
    assert (n-1)/(20*root(n))-PAD > 2
    assert Q("26.6")/root(R)-PAD > 16
    assert Q("30.8")/root(R)+PAD < 20


def record(n, ratio, code):
    d = Q(code, 1000)
    k = n/R
    s = 20*PI*R*root(n)/(n-D)
    cost = F*n*root(n)*(2/k**2+D*s**3/(3*R**3*(k-Q(".25")))
                       +20*C*root(n)*max(d-D, 0)/(n-d)**2)
    m = ratio*n
    low = d*log(ratio)
    high = log(Q(5, 4)*root(ratio)*(1+d/m)/(1-d/n))
    gap = low-high
    assert min(abs(cost-1), abs(gap)) > PAD
    forced = int(cost < 1 and gap > 0)
    row = n, ratio, code, -down(-cost), down(low), -down(-high), down(gap), forced
    predicted = (code <= 715, (code == 625 and ratio >= 6) or (code > 625 and ratio >= 3))
    return row, predicted == (cost < 1, gap > 0)


def power(code, num, den):
    margin = Q(num, den)-1+D+Q(code, 100)/(F*C*20)
    assert abs(margin) > PAD
    row = code, num, den, down(margin), int(margin > 0)
    threshold = Q(3, 8) if code == 1 else Q(2, 7)
    return row, (margin > 0) == (Q(num, den) >= threshold)


def table(name, header, records):
    rows = list(records)
    with (HERE/name).open("w", newline="") as target:
        writer = csv.writer(target, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(r for r, _ in rows)
    print("535", name, len(rows), "rows,", sum(r[-1] for r, _ in rows), "forced")
    print("535 missed forecasts", [r for r, match in rows if not match])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    checks()
    tests = (record(10**p, ratio, code) for p in (7, 9, 12) for ratio in (2, 3, 6, 10)
             for code in (500, 625, 715, 716))
    controls = (power(a, num, den) for a in (1, 100)
                for num, den in ((1, 4), (9, 32), (2, 7), (3, 10), (3, 8), (1, 2), (3, 4)))
    table("tests.csv", "N r d1000 cost input output gap forced", tests)
    table("controls.csv", "a100 num den margin forced", controls)
