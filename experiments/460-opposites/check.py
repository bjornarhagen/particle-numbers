"""Independent diameter optimization and reconstruction of 460's wave bounds."""

import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SCALE = 2**202


def frac(n, d=1):
    assert d > 0
    return n*SCALE//d, -(-n*SCALE//d)


def plus(*args):
    return sum(x[0] for x in args), sum(x[1] for x in args)


def minus(x):
    return -x[1], -x[0]


def times(a, b, *rest):
    values = [x*y for x in a for y in b]
    p = min(values)//SCALE, -(-max(values)//SCALE)
    return times(p, *rest) if rest else p


def divide(x, y):
    assert y[0] > 0
    return times(x, (SCALE*SCALE//y[1], -(-SCALE*SCALE//y[0])))


def square(x):
    return times(x, x)


def radical(y):
    assert 0 <= y[0] <= y[1] < 9*SCALE

    def bisect(v):
        lo, hi = 0, 3*SCALE
        while hi-lo > 1:
            mid = (hi+lo)//2
            if mid**2 <= v*SCALE:
                lo = mid
            else:
                hi = mid
        return lo, hi

    return bisect(y[0])[0], bisect(y[1])[1]


def arc(q):
    y = frac(0)
    for j in range(110):
        old, y = y, plus(y, frac((-1)**j, (2*j+1)*q**(2*j+1)))
    return y[0], old[1]


def attenuation(t):
    term = total = frac(1)
    assert 0 < t[0] <= t[1] < 3*SCALE
    for j in range(1, 76):
        term = times(term, t, frac(1, 2*j))
        total = plus(total, term)
    return divide(frac(1), (total[0], total[1]+term[1]))


def sincos(x):
    z = times(x, frac(1, 32))
    assert max(map(abs, z)) < SCALE//4
    v = minus(square(z))
    s = c = us = uc = frac(1)
    for j in range(1, 19):
        us = times(us, v, frac(1, 2*j*(2*j+1)))
        uc = times(uc, v, frac(1, 2*j*(2*j-1)))
        old_s, old_c = s, c
        s, c = plus(s, us), plus(c, uc)
    s = times(z, (old_s[0], s[1]))
    c = (old_c[0], c[1])
    for _ in range(5):
        s, c = times(frac(2), s, c), plus(square(c), minus(square(s)))
    return s, c


def scaled(x):
    a, b = [u*10**9//SCALE for u in x]
    assert a == b
    return a


def decision(x, cost):
    if x[0] > cost[1]:
        return 1
    if x[1] < -cost[1]:
        return -1
    assert x[0] >= -cost[0] and x[1] <= cost[0]
    return 0


def check_bounds(pi, root5, angle):
    # Expand the first four derivatives explicitly.
    a, b, d, e = [(2**j+4**j)*Q(1, 8*5**j) for j in range(1, 5)]
    derivatives = [a, b+a*a, d+3*a*b+a**3, e+4*d*a+3*b*b+6*a*a*b+a**4]
    assert all(4*z < 1 for z in derivatives)
    assert sincos(angle)[0][0]*10 > 9*SCALE
    assert sincos(times(frac(2), angle))[0][0]*50 > 33*SCALE
    assert sincos(angle)[1][1]*5000 < 1813*SCALE
    assert 3*SCALE < pi[0] < pi[1] and pi[1]*5 < SCALE*16
    assert 1 < Q(1242, 1000)-Q(81, 400)
    assert Q(1244, 1000)+Q(1, 64**2)+Q(1, 256)+Q(81, 400) < Q(733, 500)
    assert 1466000-2184**2 < -2800000
    assert Q(12, 25) < Q(1, 2)
    assert 18*pi[1] < 66*SCALE
    assert (33-28)*32 > 150 and 1-Q(1, 24) > Q(19, 20)
    assert 19*28*32 > 220*25*2
    assert (2*10**6*root5[1]+SCALE)*1788 < 8*10**9*SCALE
    x = times(pi, frac(1788, 10**9))
    assert 400000*(x[0]-times(x, x, x, frac(1, 6))[1])*100 > 224*SCALE
    assert (Q(2240, 1813)-Q(2, 125))**2 > Q(1466+19, 1000)
    assert Q(4, 250) < Q(19, 1000)


def avg(x, y):
    return times(frac(1, 2), plus(x, y))


def dimmer(x, y):
    return min(x[0], y[0]), min(x[1], y[1])


def vertex(func):
    left, mid, right = [func(frac(j)) for j in (-1, 0, 1)]
    curvature = plus(left, right, times(frac(-2), mid))
    assert curvature[1] < 0
    return divide(plus(right, minus(left)), times(frac(-2), curvature))


def optimize(B, d, lam):
    # Reconstruct the two quadratic scores and search their lower envelope.
    def pair(h):
        q = plus(d, minus(times(lam, h)))
        return [plus(B, minus(square(plus(q, w)))) for w in (h, minus(h))]

    h_mean = vertex(lambda h: avg(*pair(h)))
    top = avg(*pair(h_mean))
    choices = [vertex(lambda h: pair(h)[i]) for i in range(2)]
    choices.append(frac(0))
    if lam[1]:
        choices.append(divide(d, lam))
    scores = [dimmer(*pair(h)) for h in choices]
    index = max(range(len(scores)), key=lambda i: scores[i][0])
    assert all(v[1] < scores[index][0] for i, v in enumerate(scores) if i != index)
    return (top, scores[index]), (h_mean, choices[index])


def threshold(B, d, cos, index):
    # Both optimized values increase on this interval, where lambda > 1.
    def score(q):
        lam = times(frac(4), cos, (q, q))
        assert lam[0] > SCALE
        return optimize(B, d, lam)[0][index]

    lo, hi = SCALE, 2*SCALE
    assert score(lo)[1] < 0 < score(hi)[0]
    for _ in range(120):
        mid = (lo+hi)//2
        x = score(mid)
        if x[1] < 0:
            lo = mid
        else:
            assert x[0] > 0
            hi = mid
    return lo, hi


def setup():
    pi = times(frac(4), plus(arc(2), arc(3)))
    root5 = radical(frac(5))
    alpha = times(frac(1, 2), plus(frac(3), minus(root5)))
    angle = times(pi, alpha)
    time = times(frac(5, 2), angle)
    A = attenuation(time)
    assert 222*SCALE < A[0]*1000 <= A[1]*1000 < 224*SCALE
    c = plus(frac(-1), times(frac(17, 32), time),
             times(frac(3, 4), plus(A, frac(-1))))
    assert 0 < c[0] <= c[1] < SCALE//64
    P = plus(frac(21, 32), times(frac(-1, 2), square(c)), times(frac(-3, 16), A))
    B = plus(frac(21, 16), times(frac(-5, 16), A))
    assert 1242*SCALE < B[0]*1000 <= B[1]*1000 < 1244*SCALE
    f = divide(times(pi, frac(2, 5)), root5)
    sin, cos = sincos(angle)
    assert 0 < cos[0] and sin[0] > 0
    check_bounds(pi, root5, angle)

    def field(n, turns, shift, slopes):
        k = frac(2*n, 5)
        z = plus(times(pi, plus(times(frac(n), alpha), frac(-turns))), shift)
        s, w = sincos(z)
        third = sincos(times(frac(3), z))[1]
        # After removal of the common phase the leading term is real.
        # Only the real part of order two contributes to this power.
        first = times(c, s)
        second = plus(times(P, w), times(A, third, frac(1, 32)),
                      times(frac(-1, 2), slopes, c, s))
        return plus(times(square(k), plus(square(w), frac(-1))),
                    times(frac(2), k, w, first),
                    square(first), times(frac(2), w, second))

    def endpoint(n, turns, eta, x, y):
        # Add ±gamma before evaluating the angle and its spatial derivative.
        phases, gradient = [], []
        for sg in (sin, minus(sin)):
            sc = plus(times(y, cos), times(x, sg))
            cc = plus(times(x, cos), minus(times(y, sg)))
            phases.append(plus(times(frac(1, 16), sc),
                               times(eta, plus(square(cc), minus(square(sc))))))
            gradient.append(plus(times(frac(1, 16), cc),
                                 times(frac(-4), eta, sc, cc)))
        shift = avg(phases[0], minus(phases[1]))
        slope = times(frac(2, 5), plus(*gradient))
        return field(n, turns, shift, slope)

    def diameter(r, j, offset):
        n, turns = 2*fib(r), 2*fib(r-2)
        assert n >= 10**6
        x = divide(offset, times(frac(n, 40), sin))
        y = radical(plus(frac(1), minus(square(x))))
        assert y[0] > 0
        return (endpoint(n, turns, frac(j, 128), x, y),
                endpoint(n, turns, frac(j, 128), minus(x), minus(y)))

    return diameter, cos, B, f, c


def fib(r):
    a, b = 0, 1
    for digit in bin(r)[2:]:
        a, b = a*(2*b-a), a*a+b*b
        if digit == "1":
            a, b = b, a+b
    return a


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    tests = table("tests.csv", "j lambda mean minimum aim_mean aim_min call_mean call_min", 17)
    controls = table("controls.csv", "r n threshold_mean threshold_min first second average call", 12)
    diameter, cos, B, f, c = setup()
    d = plus(times(frac(4), f), minus(c))
    critical = [threshold(B, d, cos, i) for i in (0, 1)]
    misses = []
    for (a, b), low in zip(critical, (119, 138)):
        if not (low*SCALE < 100*a <= 100*b < (low+2)*SCALE):
            misses.append(("threshold", low))

    cost = frac(202500, 2*fib(40))
    largest = 0
    for j in range(17):
        lam = times(frac(j, 2), cos)
        limits, offsets = optimize(B, d, lam)
        centers = (avg(*diameter(40, j, offsets[0])),
                   dimmer(*diameter(40, j, offsets[1])))
        calls = [decision(v, cost) for v in centers]
        row = (j, scaled(lam), *map(scaled, limits), *map(scaled, centers), *calls)
        assert next(tests) == row
        if details:
            print("460 amplitudes", *row)
        for i, (target, value) in enumerate(zip(limits, centers)):
            expected = 1 if j > 9+2*i else -1
            if decision(target, frac(0)) != expected or calls[i] != expected:
                misses.append(("signs", j, i))
            gap = plus(target, minus(value))
            size = max(map(abs, gap))+cost[1]
            largest = max(largest, size)
            if size*500 >= SCALE:
                misses.append(("gap", j, i))

    lam = times(frac(5), cos)
    for r in range(31, 43):
        n = 2*fib(r)
        cost = frac(202500, n)
        signed = plus(times(frac(-4 if r % 2 else 4), f), minus(c))
        offset = optimize(B, signed, lam)[1][0]
        ends = diameter(r, 10, offset)
        middle = avg(*ends)
        call = decision(middle, cost)
        row = (r, n, *map(scaled, critical), *map(scaled, ends), scaled(middle), call)
        assert next(controls) == row
        if details:
            print("460 diameter", *row)
        if call != (0 if r == 31 else 1) or all(x[1] >= -cost[1] for x in ends):
            misses.append(("pair", r))
    print("460 verified constants, 17 amplitude rows and 12 diameter rows.")
    print("460 maximum error bound in billionths", -(-largest*10**9//SCALE))
    print("460 forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
