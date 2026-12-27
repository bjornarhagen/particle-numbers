"""538. Certify the length obstruction through physical time sixteen."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNIT = 10**97
PAD = Q(1, 10**56)
D, R, B = Q(".6"), Q("2.5"), Q(".002")


def atan(d):
    assert 201*d**201 > UNIT
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(100))


def exp(x):
    assert abs(x) < 3 and 21*3**160*UNIT < factorial(160)
    y, a = UNIT, x*UNIT//1
    for j in range(159, 0, -1):
        y = UNIT+y*a//(j*UNIT)
    return Q(y, UNIT)


def small(x):
    x = Q(x)
    assert 1 <= x <= 2 and 3**235 > UNIT*4
    z = (x-1)*UNIT//(x+1)
    term, total = z, 0
    for j in range(1, 235, 2):
        total += term//j
        term = term*z*z//(UNIT*UNIT)
    return Q(2*total, UNIT)


LOG2 = small(2)
LOG10 = 3*LOG2+small(Q(5, 4))
PI = Q((UNIT*(16*atan(5)-4*atan(239)))//1, UNIT)
T = R*PI/2
F = exp(-T/2)


def cell(value, upper=False):
    s = -1 if upper else 1
    ans = ((s*value-PAD)*10**9)//1
    assert ans == ((s*value+PAD)*10**9)//1
    return s*ans


def estimates():
    # The allowed phase derivatives are physical, not angular.
    a, b, d, f = [D*2**i/R**(i+1) for i in range(4)]
    assert Q(4, 27) < Q(".4")**2
    terms = [(0, a), (a*a, b), (3*a*b, d+a**3),
             (max(a**4+4*a*d, 3*b*b), f+6*a*a*b*Q(".4"))]
    assert all(u*u+v*v < Q(1, 16) for u, v in terms)
    n = Q(10**12)
    k = n/R
    assert T+PI*R*(Q(".1")-1/(2*n))/(1+D/n)-PAD > Q("4.7")
    assert T+PI*R*(Q(".1")+1/(2*n))/(1-D/n)+PAD < 5
    assert exp(-T/2+PI/(4*(k-Q(".25"))))+PAD < Q(".141")
    assert Q(".141")*(Q(".5")+92/k)**2+Q(1, 10**18) < Q(".04")
    assert exp(Q("-2.35"))*(1+92/k)**2+Q(1, 10**18)+PAD < Q(".10")
    assert F-Q(1, 10**18)-PAD > Q(".10")
    assert Q(".5")+220000*F*R**2/10**6+PAD < 1
    # Angle range for the log tangent and distinct q.
    upper = PI/(10*(1-D/n))
    assert upper+PAD < Q(".315")
    assert Q(".315")/(1-Q(".315")**2/2) < Q(".333")
    assert D < PI-PAD
    short = F*T*B/(1-D/n)+1/n
    assert 8*(short+PAD)**2 < Q(".0032")**2
    assert D*LOG2/(1+D/n)-2*D*Q(".0032")-LOG2/2 > Q(".06")
    assert 2**280*10**12 < 10**97


def interval(power, blocks):
    n = 10**power
    required = blocks*(D*LOG2/(1+D/n)-2*D*Q(".0032"))
    ratio = Q(".333")*(1+D/n)/(PI*B)
    allowed = (power*LOG10+blocks*LOG2)/2+5*LOG2+small(ratio/32)
    gap = required-allowed
    assert abs(gap) > PAD
    row = n, blocks, cell(required), cell(allowed, True), cell(gap), int(gap > 0)
    return row, (gap > 0) == (blocks >= {12: 280, 14: 320, 16: 350}[power])


def control(n):
    k = n/R
    t = Q(isqrt(n*UNIT**2), UNIT)
    assert t**2 <= n < (t+Q(1, UNIT))**2
    cost = Q(".5")+220000*F*R**2/t
    dark = exp(Q("-2.35"))*(1+92/k)**2+1/(n*t)
    assert min(abs(cost-1), abs(dark-Q(".1"))) > PAD
    passes = int(cost < 1 and dark < Q(".1"))
    row = n, cell(cost, True), cell(dark, True), passes
    return row, dark < Q(".1") and (cost < 1) == (n >= 10**12)


def write(filename, names, data):
    rows = list(data)
    with (HERE/filename).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(names.split())
        writer.writerows(r for r, _ in rows)
    print("538", filename, len(rows), "rows", sum(r[-1] for r, _ in rows), "certified")
    print("538 missed forecasts", [row for row, ok in rows if not ok])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    estimates()
    tests = (interval(p, j) for p in (12, 14, 16) for j in (250, 270, 280, 300, 320, 350))
    controls = (control(10**p) for p in (10, 11, 12, 14, 16))
    write("tests.csv", "N J required available gap forced", tests)
    write("controls.csv", "n cost dark passes", controls)
