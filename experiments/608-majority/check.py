"""Rational proof checks and a separate extrapolated mechanical solver."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import ceil, pi, prod, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SIZES = (0, 1, 10, 50, 100, 250)


def angles():
    # pi = 4(atan(1/2)+atan(1/3)), opposite consecutive partial sums.
    def bound(n):
        return 4*sum(Q((-1)**j, (2*j+1)*d**(2*j+1))
                     for d in (2, 3) for j in range(n))

    p, P = bound(12), bound(13)
    assert Q('3.14159') < p < P < Q('3.14160')
    b, B, r, R = map(Q, ('1.41421', '1.41422', '3.31662', '3.31663'))
    assert b*b < 2 < B*B and r*r < 11 < R*R
    assert Q('1.2') < 4/R < 4/r < Q('1.21') and 5/r < Q('1.51')
    t, T = p*r/2, P*R/2
    u, U = 6*p/(5/r+B), 6*P/(5/R+b)
    assert Q('5.20') < t < T < Q('5.22') and Q('6.44') < u < U < Q('6.46')
    z, Z = b*t-2*P, B*T-2*p
    assert 0 < z < Z < 2
    assert 1-Z*Z/2 > Q('.4') and 1-z*z/2+Z**4/24 < Q('.55')
    assert 0 < 3*p-B*U < 3*P-b*u < Q('.34')
    w, W = 5*p/2-4*U/r, 5*P/2-4*u/R
    assert 0 < w < W < 1 and w-W**3/6 > Q('.04')
    assert Q(11, 9)*Q('.98') > Q('1.19')
    # At T the signs of m and s1-m can differ in a split vote.
    assert 4*Q('2.93')/3-Q('2.2')/3 > Q('1.65')
    assert Q('1.65')/3+2*Q('2.93')/3 > Q('1.65')
    return P


def proof():
    P = angles()
    a = ell = Q('.001')
    assert Q(8, 11) > Q('.1')
    assert Q(25, 22)+ell < Q('1.138') and Q(14, 11)+ell < Q('1.274')
    assert Q('1.138')*(12*a+8*a*a) < Q('.0137')
    assert Q('.0137')+4*ell < Q('.018')
    assert (Q('1.274')+2*Q('1.138'))*(4*a+4*a*a)+2*ell < Q('.017')
    assert Q('1.733')**2 > 3
    assert Q('.0137')*21/Q('1.2') < Q('.24') < 2-Q('1.733')
    assert Q('.0137')*Q('5.22') < Q('.072')
    assert Q('.018')/Q('1.2') == Q('.015')
    h = Q('5.3')
    assert Q('.003')*(1+h*(1+P*Q('1.51')/2))+Q('.017')*h*h/20 < Q('.1')
    assert Q('1.733')+Q('.015')*h+Q('.1') < 2
    assert (Q('1.21')/20)**2/2+Q(4, 3)*Q('1.51')/20 < Q('.103')
    rem = Q(1, 3)-Q('.103')-Q('.015')*h-Q('.1')
    assert rem > Q('.05') and a*rem*(2-2*a) > Q('.00008')
    d, t = Q('.03'), Q('6.5')
    assert 3*a*d*d+a*a*d**3+ell*a*(4+4*d+4*a*d) < Q('.000007')
    assert Q('1.733')+Q('.015')*t < 2
    assert t*Q('.004007') < Q('.0261') < Q('1.4')*d
    assert Q('.015')*t*t+Q('.007')*t < Q('1.4')*Q('.49')
    assert (Q('1.19')-Q('.49')-Q('.261'))*a*ell*(2-2*a) > Q('5e-7')


SUB = range(1, 5)
WEIGHTS = [float(prod(Q(i*i, i*i-j*j) for j in SUB if j != i)) for i in SUB]


def propagate(signs, size, link):
    """Expand the cubic and extrapolate drift-kick-drift substeps."""
    a = size*.001
    e = link*.001
    n = 4 if link else 3
    k = 3/22

    def acceleration(x):
        t = sum(x[:3])
        s = sum(z*z for z in x[:3])
        out = []
        for i, z in enumerate(x):
            r = -z
            w = -z*z
            if i < 3:
                r += k*(t-z)
                w += k*(s-z*z)
            if link and i in (0, 3):
                other = x[3-i]
                r += e*other
                w += e*other*other
            out.append(2*r+a*(w+2*r*z)+a*a*z*w)
        return out

    def energy(x, v):
        u = [z+.5*a*z*z for z in x]
        uu = sum(z*z for z in u[:3])
        value = (1+k)*uu-k*sum(u[:3])**2+sum(w*w for w in v)/2
        return value+u[3]*(u[3]-2*e*u[0]) if link else value

    x = list(signs)+([0.] if link else [])
    v = [0.]*n
    start = energy(x, v)
    period = 2*pi/sqrt(16/11)
    times = ([period, 6*pi/(sqrt(25/11)+sqrt(2))] if link
             else [period*i for i in range(1, 5)])
    last = 0.
    for stop in times:
        count = ceil(32*(stop-last))
        h = (stop-last)/count
        for _ in range(count):
            nx, nv = x.copy(), v.copy()
            for j, weight in enumerate(WEIGHTS, 1):
                u, w = x.copy(), v.copy()
                dt = h/j
                for _ in range(j):
                    u = [u[i]+.5*dt*w[i] for i in range(n)]
                    grad = acceleration(u)
                    w = [w[i]+dt*grad[i] for i in range(n)]
                    u = [u[i]+.5*dt*w[i] for i in range(n)]
                for i in range(n):
                    nx[i] += weight*(u[i]-x[i])
                    nv[i] += weight*(w[i]-v[i])
            x, v = nx, nv
        last = stop
        yield x, v, abs(energy(x, v)/start-1)


def table(name, labels):
    with (ROOT/name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == labels.split()
        for row in rows:
            assert len(row) == len(labels.split())
            yield tuple(map(int, row))


def verify(details):
    proof()
    tests = table("tests.csv", "s1 s2 s3 a1000 j x1 x2 x3 v1 v2 v3 drift")
    controls = table("controls.csv", "s1 s2 s3 a1000 l1000 j x1 x2 x3 D velocity drift")
    error = drift = theory = 0.
    floor = float('inf')
    results = {}
    for signs in product((-1, 1), repeat=3):
        m = sum(signs)/3
        vote = 1 if m > 0 else -1
        assert vote == (max(signs[:2]) if signs[2] == 1 else min(signs[:2]))
        for size, link in product(SIZES, (0, 1, 10, 100)):
            counts = results.setdefault((size, link), [0]*(4 if not link else 3))
            for j, (x, v, gap) in enumerate(propagate(signs, size, link), 1):
                row = next(controls if link else tests)
                key = signs+(size,)+((link,) if link else ())+(j,)
                assert row[:len(key)] == key
                vals = [u*1e-10 for u in row[len(key):]]
                ref = x+([v[3]] if link else v)+[gap]
                error = max(error, max(abs(r-s) for r, s in zip(vals, ref, strict=True)))
                assert vals[-1] >= 0
                drift = max(drift, gap, vals[-1])
                norm = [z*(2+z*size*.001) for z in x]
                floor = min(floor, min(abs(z) for z in norm))
                if not link:
                    target = [m+(u-m)*(0, -1, 0, 1)[j-1] for u in signs]
                    speed = [-sqrt(25/11)*(u-m)*(1, 0, -1, 0)[j-1] for u in signs]
                    if size == 0:
                        theory = max(theory, max(abs(b-c) for b, c in zip(target+speed, x+v)))
                    counts[j-1] += all(b*c > 0 for b, c in zip(target, norm))
                else:
                    if j == 1:
                        counts[0] += all(z*vote > 0 for z in norm[:3])
                    counts[j] += norm[3]*(signs[0] if j == 1 else vote) > 0
    assert next(tests, None) is None and next(controls, None) is None
    assert theory < 1e-8 and error < 1e-6
    print("max discrepancy, drift, linear difference, min absolute normalized intensity",
          error, drift, theory, floor)
    print("small amplitude, stress failure",
          results[1, 0] == [8]*4 and results[1, 1] == [8]*3,
          any(min(v) < 8 for v in results.values()))
    if details:
        for key, counts in results.items():
            print(key, counts)
    print("608 verified", 192, 288)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
