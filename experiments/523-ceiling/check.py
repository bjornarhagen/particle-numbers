"""523. Independent integer search, ratio checks and interpolation costs."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRID = 1 << 380
PAD = Q(1, 10**65)


def arc(d):
    return sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(210))


PI = Q((4*GRID*(arc(2)+arc(3)))//1, GRID)


def uniform():
    # r=1/t at its largest allowed value.
    r = Q(1, 1000)
    p = Q("3.142")
    assert Q("3.141") < PI-PAD < PI+PAD < p
    assert 200*p*(r**2+r**4) < 1
    assert (1-2*r)*(1+r+r*r) < 1-r
    assert 2+320*r < Q(5, 2)
    assert Q(5, 2)+1+r < 4
    assert 1-4*r > Q(400, 402) and 8*p < 26
    assert 402*r**4 < Q(1, 10**7)
    # z-grid locations and reciprocals of the separation bounds.
    assert p*(800*r**2+400/(1-5*r/2)) < 1300
    delta = 520*r**2
    assert delta < r
    assert 160*(PI-PAD)*(1-delta*delta/2) > 500
    W = 1-r*r
    assert W*Q("1.001")**2 > 1 and r*r < Q(".002")**2*W**3
    assert (1+2*r*r)**2 < Q("1.01")**2*W**5
    # Costs below are multiplied by t. A perturbed datum costs
    # 810000/t^5 here. Both successive divided differences use the
    # shortest distance, then the second uses the full gap.
    err = Q(810000)*r**5
    short_inv = (1+r)/(500*r**3)
    full_inv = 1/(500*r*r)
    assert (2000*402)**2 < 810000**2*W
    first = 2*err*short_inv
    assert 26*Q("1.001")+err < 27
    assert 26*Q(".002")+first < Q(".06")
    assert 13*Q("1.01")+2*first*full_inv < 27
    assert Q(".06")+2*r*27 < Q(".12")
    assert 27+r*Q(".06")+27*r*r < 28
    total = 28+Q(".12")/2+Q(27, 2)
    assert total < 42
    d = [42*r*Q(6, 5)**j for j in range(1, 5)]
    a, b, c, z = d
    assert max(d) < Q(".088")
    assert max(a, b+a*a, c+3*a*b+a**3,
               z+4*a*c+3*b*b+6*a*a*b+a**4) < Q(1, 4)
    # Phase selection and scaled log-height comparison at every face.
    q = 402*r**4
    assert 2*(PI-PAD) > 6*402*r**3
    assert 2*Q("1.875")+2000*r**2 < 4
    assert 4 < 5*(1-q/4)
    assert 5*p/4+1300*r*r+5*q*q+2*q < 4
    assert 2*Q(".43")*(1300+5*402**2*r**6) < 1119
    assert (2*7487+Q(5, 4))*402*r*r < 2000-1119


def pair(t, q):
    m = t*t
    if min(q, m-q) < t:
        return t+1, 1 if q < t else t
    # Walk the signed residues, preserving h*q = u*m+res.
    u = res = 0
    for h in range(1, t+1):
        res += q
        if res+res > m:
            res -= m
            u += 1
        if abs(res) < t:
            assert abs(h*q-u*m) < t and 0 < u < h
            return h, u
    raise AssertionError("no close residue")


def details(t, q):
    h, u = pair(t, q)
    m = t*t
    d, rest = divmod(m, h)
    a = d*u-q
    b = -rest-a
    gap = max(-a, -b, a+u, b+h-u)
    assert gap <= t-1
    return h, u, d, gap


def height(y):
    x = 5*PI/8+y/2
    assert 0 < x < 2 and factorial(131) > GRID*2**132
    total = term = GRID
    for j in range(1, 131):
        term = (term*x)//j
        total += term
    H = Q(GRID, total)
    z = ((H-PAD)*10**40)//1
    assert z == ((H+PAD)*10**40)//1
    return z


def targets(t, q):
    m = t*t
    h, u, d, gap = details(t, q)
    w = h*(d+1)
    J = 2*(Q(t**3*(t-1), 320*w)//1)
    N = J*w
    n = N-J*h
    assert 10**7 <= n < N and n % 2 == N % 2 == 0
    assert J >= Q(m, 160)*(1-Q(5, 2*t))
    goal = []
    for count in (n, N):
        k = Q(2*count, 5)
        w = count//J
        shift = 2*PI*(1-Q(160*count, m*m))
        assert shift >= 2*PI/t and shift < Q(26, t)
        y = [(PI*(2+step)-shift)/k for step in (0, w*u//h, w)]
        assert y[0] == 800*PI/(m*m)
        assert y[2] < Q(1300, m)
        assert min(y[1]-y[0], y[2]-y[1])*Q(".3996") > Q(500, m*(t+1))
        assert (y[2]-y[0])*Q(".3996") > Q(500, m)
        goal.append(y)
    assert goal[0] == goal[1]
    values = list(map(height, goal[0]))
    assert values[0] > values[1] > values[2]
    return (t, q, h, u, d, J, n, N, gap, *values)


def tests():
    for t in (1000, 2000, 10000, 10**6):
        m = t*t
        lo, hi = 0, m
        while lo+1 < hi:
            mid = (lo+hi)//2
            if mid*(mid+m) < m*m:
                lo = mid
            else:
                hi = mid
        for q in (1, t-1, t, t+1, m//3, m//2, lo, m-1):
            yield targets(t, q)


def controls():
    for t in range(2, 46):
        maximum = max(details(t, q)[3] for q in range(1, t*t))
        assert maximum == t-1
        yield (t, t*t-1, (t-1)**2, 2*(t-1), maximum)


def verify(path, header, expected, total, verbose):
    with (ROOT/path).open(newline="") as f:
        raw = csv.reader(f)
        assert next(raw) == header.split()
        rows = [tuple(map(int, x)) for x in raw]
    assert len(rows) == len(expected) == total
    for a, b in zip(rows, expected):
        assert a == b, (a, b)
        if verbose:
            print(path, *a)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    uniform()
    verify("tests.csv", "t q h u d J n0 n1 max_change b0 b1 b2", list(tests()), 32, args.details)
    verify("controls.csv", "t splits ordinary edge max_change", list(controls()), 44, args.details)
    print("523 verified 32 target triples and 44 complete split ranges")
