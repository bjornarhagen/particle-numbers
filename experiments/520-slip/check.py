"""520. Independent replay via a binary grid and bounds on secant slopes."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
Z = 1 << 430
PAD = F(1, 10**64)


def pi():
    a = sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for d in (2, 3) for j in range(230))
    return F((4*Z*a)//1, Z)


P = pi()
T = 5*P/4


def level(y):
    a = val = Z
    r = ((T+y)*Z)//2
    assert 0 <= r < 2*Z
    for j in range(1, 151):
        a = a*r//(Z*j)
        val += a
    return F(Z, val)


def floor_root(x):
    lo, hi = 0, 1
    while hi*hi <= x:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid*mid <= x:
            lo = mid
        else:
            hi = mid
    return lo


def coefficient_test(k, y, residual, rate, kd):
    # The two columns at the first point are cos(.4 u)
    # and 1.25 sin(.8 u). At the difference equation use
    # the derivative ranges over both points.
    v = F(1, 4)
    intercept = residual+8/k
    xx = 1-F(2, 25)*(F("4.72")/k)**2
    det = xx*(1-F(8, 25)*y*y)
    assert det > F(999, 1000)
    slope = (rate+16/kd+4*y*intercept/25)/det
    value = (intercept+slope*F("4.72")/k)/xx
    assert slope+PAD < F(201, 1000) and value+PAD < F(6, 1000)
    assert v*(8/k)/(k-v)+4/k < 5/k
    assert (8+v*F("4.72"))/k < F(1, 1000)


def check_bounds():
    assert 8*Z < 2**461 and 2**152*Z < factorial(151)
    k = F(4000000)
    lo, hi = F("3.14159"), F("3.14160")
    assert lo < P-PAD < P+PAD < hi
    assert F("1.568") < lo/2-F("4.72")**2/(8*k)
    assert 3*hi/2 < F("4.72") < F("6.29")
    assert (F("19.8")+F(2, 2000))**2*F("3.145") < 400*lo
    assert F("28.32")**2*F("1.568") > 400*hi
    assert (F("28.32")+F(1, 2000)) < F("40.5")
    e = F(1, 39600)+F(1, 10**7)
    assert e < F(".000026")
    assert lo*39600 > (1+e)*120000
    assert (F("4.72")+hi*(F("28.32")*2000+2))/k < F(".045")
    assert T+F(".045")+2/k+PAD < 4
    a = F(1, 200)+F("4.72")*e
    assert a+8/k < F(".0052")
    coefficient_test(k, F(".045"), a, F(1, 5), 120000*F(1))
    # Derivative lengths bounded from separate angle derivative bounds.
    p, r, t, z = [(6*F(2, 5)**j+201*F(4, 5)**(j-1))/1000 for j in (1, 2, 3, 4)]
    assert p < F(1, 4) and p**4+r*r < F(1, 16)
    assert (3*p*r)**2+(t+p**3)**2 < F(1, 16)
    assert (p**4+4*p*t+3*r*r)**2+(z+6*p*p*r)**2 < F(1, 16)
    assert F(1, 250)*k > 4*(1+1/(4*k))
    assert 7486/k < min(2-F("1.875"), F(".56")-F(".55"))
    # Possible counts with the wrong return interval.
    gap = F("176.5")
    assert 10**7-F(".955") > gap*56641
    assert gap-2*F(".955") > 174
    mean = ((gap-175)*F(2, 5)-F(".264"))/2
    assert 5*hi/8-4*(F(".25")+mean)**2+F(".004") < F("1.3")
    assert (70+F(".764"))*F("6.288")/k+F("1.3") < lo/2
    assert (1+F(1, 10**7))*(1+F(2, 39600))+F(1, 10**7) < F("1.0001")
    assert F("1.0001") < F(".9999")*F("1.001")
    assert (2*lo-4/k) > F("1.001")*(3*hi/2+4/k)
    assert F(".55") > F(".54")*((1+F(".8")/k)**2+F(".55")/(k*k))
    assert F(".6")*lo > F("1.46")*(1+F(".8")/k)


def rule(y, gap_length, steps, candidate):
    r = steps*P/gap_length
    assert abs(r-2*F(candidate, 5)) <= F(1, 5)
    passed = []
    for m in range(max(10**7, candidate-2), candidate+3):
        distance = abs(r-F(2*m, 5))
        if 500*distance > 191:
            continue
        u = max(0, distance-F(33, 250))
        offset = r*y+m*P/2
        idx = offset//P
        err = min(offset-idx*P, (idx+1)*P-offset)
        margin = T/4-2*(u+F(1, 4))**2+F(1, 500)-err
        assert abs(margin) > PAD
        if margin > 0:
            passed.append(m)
    return passed[0] if len(passed) == 1 else 0


def cut(v, digits=12):
    z = (v-PAD)*10**digits//1
    assert z == (v+PAD)*10**digits//1
    return z


def fib(n):
    a, b = 0, 1
    for bit in bin(n)[2:]:
        a, b = a*(2*b-a), a*a+b*b
        if bit == "1":
            a, b = b, a+b
    return a


def replay(n, h, index, misses):
    k = F(2*n, 5)
    a = P if n % 2 == 0 else 3*P/2
    y = (a+F(1-n % 2, 200))/k
    height = level(y)
    square = 400*P*level(0)/(level(0)-height)
    m = floor_root(square)
    assert m*m+PAD < square < (m+1)**2-PAD
    g = m+h
    q = 2*(n//(2*g))
    if n >= g*(q+1):
        q += 2
    assert q > 0 and q % 2 == 0
    rate = F(2*(g*q-n), 5*(2*g+1))
    d = P*g/(k+rate)
    assert k*d > 120000 and y+d < F(".045")
    ends = []
    blank = []
    for s, number in enumerate((n, n+q)):
        K = F(2*number, 5)
        j = number//2+1+number % 2
        assert 2*j-number == 2*a/P
        assert j > 1 and j+g+s < number
        r = (g+s)*P/d-K
        assert abs(r) < F(1, 5) and r == (-1)**s*rate
        assert abs(a-K*y)+8/k < F(".0052")
        coefficient_test(k, y+d, abs(a-K*y), abs(r), k*d)
        assert a-P-(a-K*y)-(8+F("4.72")/4)/k > F(".004")
        assert a-2*P-(a-K*y)+(8+F("4.72")/4)/k < 0
        ends.append(rule(y, d, g+s, number))
        base = level((2*P if number % 2 == 0 else 3*P/2)/K)
        blank.append(base*(1+(2 if not s else F(11, 20))/(K*K)))
    root = F(floor_root(n*Z*Z), Z)
    separation = n*root*(blank[1]-blank[0])
    if n == 10**7 and q != 176:
        misses.append(("first", h))
    if index and not n < n+q < fib(index+1):
        misses.append(("Fibonacci", n, h))
    if ends != [n, n+q]:
        misses.append(("reader", n, h))
    if not F(1, 20)+PAD < separation < F(13, 200)-PAD:
        misses.append(("plain", n, h))
    return ((n, h, m, q, cut(height, 40), cut(level(y+d), 40), (rate*10**12)//1),
            (n, h, g, *ends, cut(separation)))


def verify(name, header, rows):
    with (HERE/name).open(newline="") as stream:
        tab = csv.reader(stream)
        assert next(tab) == header.split()
        for i, row in enumerate(rows, 2):
            actual = next(tab)
            assert actual == list(map(str, row)), (name, i, row, actual)
        assert next(tab, None) is None


def audit(details):
    check_bounds()
    misses, pairs = [], []
    for idx in (0, 1, 36, 37, 51, 60):
        n = fib(idx) if idx >= 2 else 10**7+idx
        for h in (-1, 0):
            pairs.append(replay(n, h, idx if idx >= 2 else 0, misses))
    tests, controls = zip(*pairs)
    verify("tests.csv", "n h m q b bprime D", tests)
    verify("controls.csv", "n h g short long bare", controls)
    if details:
        print("520 count differences", [r[3] for r in tests])
        print("520 bare separations in trillionths", [r[-1] for r in controls])
    print("520 verified", len(tests), "examples and", len(controls), "controls")
    print("520 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
