"""524. Replay using binary fixed-point series and interval membership."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
Z = 1 << 390
PAD = Q(1, 10**53)


def circle():
    v = sum(Q((-1)**i, (2*i+1)*d**(2*i+1))
            for d in (2, 3) for i in range(210))
    return Q((4*Z*v)//1, Z)


def damp(t):
    assert 0 < t < 4
    y = (Z*t)//2
    a = total = Z
    for i in range(1, 151):
        a = a*y//(i*Z)
        total += a
    return Q(Z, total)


def series(u):
    # log(1+u), 0 <= u <= 1/2.
    assert 0 <= u <= Q(1, 2)
    z = (u*Z)//1
    term, out = z, 0
    for i in range(1, 421):
        out += term//i
        term = -term*z//Z
    return Q(out, Z)


BASE = series(Q(1, 2))
PI = circle()
T = 5*PI/4
F = damp(T)


def log(x):
    assert 1 <= x < 2**30
    n = 0
    while 2*x > 3:
        n += 1
        x = 2*x/3
    assert n <= 52
    return series(x-1)+n*BASE


def root(x):
    lo, hi = 0, 2**500
    while hi-lo > 1:
        m = (hi+lo)//2
        if m*m <= x:
            lo = m
        else:
            hi = m
    assert lo*lo <= x < hi*hi
    return lo


def floor(x, digits=0):
    v = ((x-PAD)*10**digits)//1
    assert v == ((x+PAD)*10**digits)//1, "rounding open"
    return v


def bounds():
    assert 8*Z < 2**421 and factorial(151) > 2**152*Z
    assert 198*2000//30 == 13200
    assert Q(13, 10000)+Q(2, 3) < Q(67, 100)
    assert 4*(Q(13, 10000)+Q(67, 100)**2/13199) < Q(6, 1000)
    for modulus, mult, size in ((6, Q(6, 5), 5), (4, Q(4, 3), 3)):
        assert mult*size == modulus and 2*Q(506, 1000) < mult
        for z in range(-2, 3):
            assert (mult*z) % modulus == (mult*(z % size)) % modulus
    # (1+s/m)/(1+1/(2m))² lies between 1-3/m and 1.
    m = 639*89
    assert 178*(m-1) >= 10**7
    assert (m-1)*PI > 120000+PAD
    assert Q(472, 100*4000000)+5*PI/356+PAD < Q(45, 1000)
    assert 400*PI/m**2+PAD < Q(1, 10**6)
    lo = Q(640, 639)*(1-Q(3, m))
    hi = Q(640, 639)/(1-Q(1, 10**6))
    assert PI*(lo-1)-PAD > Q(".0045")
    assert PI*(hi-1)+PAD < Q(".0051")
    assert Q(".0051")+Q(8, 4000000) < Q(".0052")
    assert Q(".0045")-Q("9.18")/4000000 > Q(".004")


def stride(b):
    assert 1-b/F > Q(1, 10**10)
    q = (400*PI)*F/(F-b)
    m = root(q)
    assert m*m+PAD < q < (m+1)**2-PAD
    return m


def invert(t, tail, steps):
    r = PI*steps/(tail-t)
    point = r*5/2
    k = point//1
    candidates = []
    for n in range(max(10**7, k-1), k+3):
        length = abs(point-n)
        assert abs(length-Q(191, 200)) > PAD
        if length > Q(191, 200):
            continue
        extra = max(Q(0), 2*length/5-Q(33, 250))
        z = r*t+n*PI/2
        dist = abs(z-PI*((z+PI/2)//PI))
        margin = T/4+Q(1, 500)-2*(Q(1, 4)+extra)**2-dist
        assert abs(margin) > PAD
        if margin > 0:
            candidates.append(n)
    return candidates[0] if len(candidates) == 1 else 0


def label_pair(x, y, z, m, size):
    q = m//3
    unit = Q(6, 5) if size == 6 else Q(4, 3)
    # The label is the only part of the computation using y.
    value = floor(q*unit*3*log((y-x)/x)) % size
    phase = 3*unit*q*log((z-x)*q/(x*m))
    pos = ((2*value+1)*Q(1, 2)-phase) % size
    radius = Q(506, 1000)
    choice = (pos+unit/2)//unit
    assert abs(pos-choice*unit)+PAD < radius
    slots = 5 if size == 6 else 3
    t = slots//2
    recovered = (choice+t) % slots-t
    total = {2: 1, -2: -1, 1: -1, -1: 1, 0: 0}[recovered]
    return value, recovered, invert(x, z, m+total)


def samples(misses):
    for n in (10000000, 10000001, 14930352, 24157817, 10000000000):
        k = Q(2*n, 5)
        eps = Q(root(n*Z*Z), Z*n*n)
        def height(shift):
            return damp(T+PI*(4+2*shift-n % 2)/(2*k))
        assert height(-2) >= F and height(-1)*(1+2/k**2)+PAD < F
        for a, b in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)):
            for j in range(4):
                sign = -1 if j % 2 == 0 else 1
                bias = Q(9*sign, 10)*eps
                b0 = height(0)+bias
                m = stride(b0)
                b1 = height(m//3+a)-bias
                b2 = height(m+a+b)+(bias if j < 2 else -bias)
                assert T+PI*(m+4)/k+PAD < 4
                for i, measured in ((0, b0), (m//3+a, b1), (m+a+b, b2)):
                    h = height(i)
                    assert abs(h-measured)+2*h/k**2+PAD < eps
                x, y, z = (2*log(F/t) for t in (b0, b1, b2))
                assert min(x, y-x, z-y) > Q(1, 10**10)
                assert abs(m*(y-x)/(z-x)-m//3-Q(2*a-b, 3))+PAD < Q(".0013")
                full = label_pair(x, y, z, m, 6)
                part = label_pair(x, y, z, m, 4)
                if full[1:] != (2*a-b, n) or part[1:] != (-a-b, n):
                    misses.append((n, a, b, j))
                yield (n, a, b, j, m, floor(b0, 30), floor(b1, 30),
                       floor(b2, 30), *full, *part)


def triples():
    for p in (178, 180, 1000, 10000):
        m = 639*(p//2)
        b = F*(1-1600*PI/(2*m+1)**2)
        assert stride(b) == m
        u = 2*log(F/b)
        d = 5*PI/(2*p)
        last = damp(T+d)*b/F
        for s in (-1, 0, 1):
            n = p*(m+s)
            k = Q(2*n, 5)
            shift = k*u-PI
            assert n >= 10**7 and n % 2 == 0 and (m+s)*PI == k*d
            assert Q(".0045")+PAD < shift < Q(".0051")-PAD
            assert u+d+PAD < Q(".045") and k*d > 120000+PAD
            assert shift+8/k+PAD < Q(".0052") and k*u+PAD < Q("4.72")
            possibilities = [(a, s-a) for a in (-1, 0, 1) if abs(a)+abs(s-a) <= 1]
            assert len(possibilities) == 1+abs(s)
            yield (p, s, n, m, floor(b, 30), floor(last, 30),
                   floor(shift, 12), len(possibilities))


def verify(name, columns, expected):
    with (HERE/name).open(newline="") as source:
        rows = csv.reader(source)
        assert next(rows) == columns.split()
        for i, result in enumerate(expected, 2):
            got = next(rows)
            assert got == list(map(str, result)), (name, i, got, result)
        assert next(rows, None) is None


def audit(details):
    bounds()
    misses = []
    data = list(samples(misses))
    controls = list(triples())
    assert len(data) == 100 and len(controls) == 12
    verify("tests.csv", "n e1 e2 case m b0 b1 b2 r6 z6 n6 r4 z4 n4", data)
    verify("controls.csv", "p s n m b0 b2 phase patterns", controls)
    if details:
        print("524 observed labels", *(sorted(set(r[j] for r in data)) for j in (8, 11)))
        print("524 possible counts per common pair", [r[2] for r in controls])
    print("524 checked", len(data), "measurements and", len(controls), "examples")
    print("524 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
