"""516. Replay with a binary grid and monotone bisection of each center."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
Z = 1 << 500
EPS = Q(1, 10**60)


def constants():
    # pi/4 = atan(1/2)+atan(1/3).
    a = sum(Q((-1)**i, (2*i+1)*d**(2*i+1))
            for d in (2, 3) for i in range(260))
    return Q((4*Z*a)//1, Z)


def attenuation(t):
    assert 0 < t < 4
    x = (Z*t)//2
    v = p = Z
    for i in range(1, 171):
        v = v*x//(i*Z)
        p += v
    return Q(Z, p)


def sqrt(n):
    lo, hi = 0, 10**9*Z
    while hi-lo > 1:
        m = (lo+hi)//2
        if m*m <= n*Z*Z:
            lo = m
        else:
            hi = m
    return Q(lo, Z)


P = constants()
T = 5*P/4
F = attenuation(T)
COST = 15*P*F/64


def kappa(t, f):
    c = -1+17*t/32-3*(1-f)/4
    return 1+5*(1-f)/16-c/2+Q(1, 16)


def bounds():
    k = 40000000
    x, c, h = Q(1, 1000), Q(118, 1000), Q(1, 4)
    assert 8*Z < 2**521 and 2**172*Z < factorial(171)
    assert 10**120 < Z and 100**83 > Z
    assert Q(314159, 100000) < P-EPS < P+EPS < Q(31416, 10000)
    pi = Q(31416, 10000)
    assert Q(14036, 100000) < F-EPS < F+EPS < Q(14037, 100000)
    assert T+6*x+Q(2, k)+EPS < 4
    assert Q(15, 8)+Q(7487, k) < 2
    assert Q(2, k)+(c+4*x+Q(7600, k))*x < x
    assert pi*29/16 < Q(571, 100)*(1-h/k)
    assert (P-EPS)*3/16 > Q(58, 100)*(1+h/k)
    assert pi < Q(315, 100)*(1-h/k)
    assert (1+4*x)*(1-3*x-3*x/k) > 1
    # Y-C <= -4x+4Cx+1/k, independently of w.
    assert 4*c+1 < 2
    assert pi/8+2*c < 1
    assert 2*Q(43, 100)*pi < 4*(1-h/k)
    assert 2*P-4 > Q(8, k)+EPS
    assert (2-2*c)*4 > pi*Q(3, 2)
    assert 1+Q(36, 8*k) < 2
    assert Q(2, k)+2*(1+h*2/k)*(Q(2, k)+x*(1+4*x)*c) < Q(4, 10000)
    assert pi/16+Q(4, 10000) < Q(354, 1000)-Q(1372, 10000)-Q(2001, 100000)
    # Independently enclose the derivative norms in boxes of |cos(2 theta)|.
    u = Q(1, 1000)
    assert 3*pi*x/40 < u
    for i in range(100):
        p = (i+1)*h/100+2*u/5
        q2 = (1-Q(i, 100)**2)/25+2*u/5**2+u**2
        r = 16*p/25+Q(192, 1000)*u
        assert p**4+q2 < h*h
        assert (3*p)**2*q2+(r+p**3)**2 < h*h
        re = p**4+4*p*r+3*q2
        # q''' = -.64 q' plus the first harmonic correction.
        im2 = (Q(16, 25)+6*p*p)**2*q2
        assert re*re+im2+u < h*h
    assert pi*(1+Q(3, 40*k)) < Q(315, 100)*(1-h/k)
    assert Q(315, 100)**2/8+(Q(3, 50)+3*pi/40)*pi < Q(11, 5)
    assert Q(43, 100)*Q(315, 100) < Q(14, 10)
    assert Q(15, 8)*Q(8, 5) == 3
    assert (1+2*x)*(1-Q(1575, 1000)*x-2*x/k) > 1
    assert (1+Q(4, 5*k))**2 < 1+Q(2, k)
    assert (1+2*x)**2 < 1+5*x
    assert Q(5, 2)+5*(c+Q(5, 2)*x+Q(7490, k)) < 4
    assert pi*pi/2+Q(2, 5)*pi+Q(15, 8) < 9
    assert (Q("12.65")-Q(2, 100000))**2*(P-Q(9, 4*10**9)) > 160*P+EPS
    assert Q("12.65")/40000 < x
    assert Q(".14037")*Q(25, 4)*Q("12.65")*(
        c+Q("12.65")/10000+Q(7600, 4*10**9)) < Q("1.33")


def trig(x, sine):
    assert abs(x) < Q(1, 100)
    v = (x*Z)//1
    y = total = v if sine else Z
    for i in range(1, 43):
        j = 2*i+int(sine)
        y = -y*v*v//(Z*Z*j*(j-1))
        total += y
    return Q(total, Z)


def peak(n, sign, a, x):
    # Solve z=K y=x+psi(T-y) by monotonicity. The derivative
    # of z-psi(T-z/K) exceeds .99 and |psi|<1.
    k = Q(2*n, 5)
    lo, hi = x-1, x+1
    for _ in range(420):
        mid = (lo+hi)/2
        y = mid/k
        psi = sign*(a*trig(2*y/5, False)-(1-4*a)*5*trig(4*y/5, True)/16)
        err = mid-x-psi
        if abs(err) < Q(1, 10**125):
            break
        if err > 0:
            hi = mid
        else:
            lo = mid
    assert abs(err) < Q(1, 10**123)
    t = T-y
    h = attenuation(t)
    adj = kappa(t, h)
    return tuple(h*(1+(adj+sgn*7486/k)/k**2) for sgn in (-1, 1))


def fib(i):
    a, b = 0, 1
    for bit in bin(i)[2:]:
        a, b = a*(2*b-a), a*a+b*b
        if bit == "1":
            a, b = b, a+b
    return a


def gap(n, w):
    assert 10**8 < n < 10**16 and w*2500 <= n
    return F*Q(125*(4*w*w+7600), 8*n*w)


def report(n, x):
    return attenuation(T-Q(5, 2*n+2)*x-Q(25, 2*n*n)*kappa(T, F))


def sample(n, w, a, x):
    reading = report(n, x)
    assert (reading-F if x >= 0 else F-reading) > EPS
    for launch, sign in ((n, 1), (n+2, -1)):
        lo, hi = peak(launch, sign, a, x)
        radius = (COST+gap(n, w))*w/(launch*launch)
        assert reading-radius+EPS < lo < hi < reading+radius-EPS
    return cell(reading, 40)


def cell(v, digits=12):
    lower = ((v-EPS)*10**digits)//1
    assert lower == ((v+EPS)*10**digits)//1, "ambiguous cell"
    return lower


def blocks(misses):
    for idx in (40, 50, 61, 70):
        n = fib(idx)
        assert n % 2 == 1 and n+2 < fib(idx+1)
        for i, size in enumerate((1, sqrt(n)//1, n//5000)):
            w = 2*size-1
            lower = COST-gap(n, w)
            upper = COST+gap(n, w)
            if not (Q(".099")+EPS < lower < COST-EPS < COST+EPS < upper < Q(".108")-EPS):
                misses.append(("range", n, w))
            if idx == 70 and i == 1 and upper-lower+EPS >= Q(1, 100000):
                misses.append("square root width")
            ends = [sample(n, w, Q(0), P*z*w/2) for z in (1, -1)]
            yield (n, size, w, *ends, cell(lower), -cell(-upper))


def controls(misses):
    limit = COST*sqrt(160)
    for idx in (51, 60, 69, 78):
        n = fib(idx)
        assert n % 2 == 0 and n+2 < fib(idx+1)
        ratio = 400*P*F/(F-report(n, -2*P))
        a, b = 0, 10**11
        while a+1 < b:
            m = (a+b)//2
            if m*m < ratio:
                a = m
            else:
                b = m
        assert a*a+EPS < ratio < b*b-EPS
        g = a
        w = g+2
        d = 3*P*w/(16*n)
        _, _, second, last = [sample(n, w, d, -i*P) for i in (0, 1, 2, w)]
        cost = w*(COST+gap(n, w))/sqrt(n)
        _, high0 = peak(n, 1, Q(0), -w*P)
        low1, _ = peak(n+2, -1, Q(0), -w*P)
        plain = (low1-high0)/(sqrt(n)/n**2+sqrt(n+2)/(n+2)**2)
        if not (Q("1.307")+EPS < limit < cost-2*EPS < Q("1.33")-3*EPS):
            misses.append(("adaptive", n))
        if plain-EPS <= Q(5, 2):
            misses.append(("plain", n))
        if idx == 78 and cost-limit+EPS >= Q(1, 10000):
            misses.append("stride width")
        yield (n, g, second, last, cell(limit), -cell(-cost), cell(plain))


def verify(name, columns, rows):
    with (HERE/name).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == columns.split()
        for j, result in enumerate(rows, 2):
            got = next(table)
            assert got == list(map(str, result)), (name, j, got, result)
        assert next(table, None) is None


def audit(details):
    bounds()
    misses = []
    tests = list(blocks(misses))
    ctrl = list(controls(misses))
    assert len(tests) == 12 and len(ctrl) == 4
    verify("tests.csv", "n m w first last lower upper", tests)
    verify("controls.csv", "n g second last limit upper plain", ctrl)
    if details:
        print("516 root-size interval widths", [r[-1]-r[-2] for r in tests[1::3]])
        print("516 adaptive bounds (trillionths)", [(r[1], *r[-3:]) for r in ctrl])
    print("516 checked", len(tests), "blocks and", len(ctrl), "adaptive gaps")
    print("516 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
