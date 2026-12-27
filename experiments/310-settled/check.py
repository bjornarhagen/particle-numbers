"""310. Independent interval Taylor proof for the two scalar equations."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path


S = 2**384
D = 10**8


def div(pair, n):
    a, b = pair
    return a//n, -((-b)//n)


def minus(pair):
    a, b = pair
    return -b, -a


def product(a, b):
    p, q = a
    r, s = b
    values = p*r, p*s, q*r, q*s
    return min(values), max(values)


def coefficient(p, q, j):
    lo = hi = 0
    for k in range(j+1):
        x, y = product(p[k], q[j-k])
        lo += x
        hi += y
    return div((lo, hi), S)


def step(data, c, tail=None):
    # With no tail, majorize all signs by plus and return term 64.
    u, v, w = ([z] for z in data)
    factor = []
    for j in range(64 if tail is None else 63):
        p, q = coefficient(u, u, j)
        a, b = w[j]
        f = (p+c*a, q+c*b)
        if tail is not None:
            f = minus(f)
        if j == 0:
            f = (S+f[0], S+f[1])
        factor.append(f)
        x, y = coefficient(factor, u, j)
        l, h = v[j] if tail is None else minus(v[j])
        m = 16*(j+1)
        u.append(div(v[j], m))
        v.append(div((2*x+l, 2*y+h), 2*m))
        w.append(div(w[j] if tail is None else minus(w[j]), 2*m))
    if tail is None:
        return tuple(p[-1][1] for p in (u, v, w))
    return tuple((sum(x for x, y in p)-e, sum(y for x, y in p)+e)
                 for p, e in zip((u, v, w), tail))


def verify(data, row):
    u, v, _ = data
    p, q = product(u, u)
    a, b = product(v, v)
    delta = S*S-q, S*S-p
    x, y = product(delta, delta)
    e = div((2*S*S*a+x, 2*S*S*b+y), 4*S**3)
    for (l, h), lo, hi in zip((u, v, e), row[::2], row[1::2]):
        assert hi-lo <= 5 and S*lo <= l*D <= h*D <= S*hi


def rows(name, header):
    with Path(__file__).with_name(name).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == header.split()
        yield from table


def short_wave(t):
    # Horner recurrence. At degree 16 the remaining factor is
    # in [1, 1/(1-x/17)] by geometric series.
    x = Q(t, 8)
    lo, hi = Q(1), 1/(1-x/17)
    for j in range(16, 0, -1):
        lo, hi = 1+x*lo/j, 1+x*hi/j
    assert hi < 6 or lo > 6
    return lo > 6


def check(details):
    capture = rows("capture.csv", "launch time u_lo u_hi v_lo v_hi e_lo e_hi")
    bounds = rows("bounds.csv", "launch time e_hi tail total below_barrier short_wave")
    tail = step([(2*S, 2*S), (S, S), (S, S)], 2)
    misses = []
    for name, c in (("standing", 1), ("traveling", 2)):
        point = [(x, x) for x in (S//2, 0, S)]
        for t in range(2, 17, 2):
            for _ in range(32):
                point = step(point, c, tail)
            sample = next(capture)
            assert len(sample) == 8 and sample[:2] == [name, str(t)]
            row = list(map(int, sample[2:]))
            verify(point, row)
            if details:
                print(name, t, "U,V,E in units of 1e-8", row)
            if t not in (6, 16):
                continue
            test = next(bounds)
            assert test[:2] == [name, str(t)]
            e, work, total, barrier, short = map(Q, test[2:])
            assert e == row[-1] and work == Q(3**(t+2), 2*8**t)
            assert total == e/D+work and barrier == (64*total < 9)
            assert short == short_wave(t)
            if short != (t == 16):
                misses.append((name, t, "short"))
            sign_ok = 2*row[0] > D if c == 1 else (10 if t == 6 else 2)*row[1] < -D
            if not sign_ok:
                misses.append((name, t, "direction"))
            if t == 16 and (not barrier or 100*e >= 9*D):
                misses.append((name, t, "energy"))
    assert next(capture, None) is next(bounds, None) is None
    print("310 checked 16 enclosures and 4 tail tests. Misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
