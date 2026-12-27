"""Review the four-field bounds via displacement jets and packed defects."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import ceil, floor, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = 10**90
TICK = 10**18
BITS = 1280


def rows(path, header):
    with path.open(newline="") as stream:
        r = csv.reader(stream)
        assert next(r) == header.split()
        result = [tuple(int(t) for t in row) for row in r]
    assert all(len(row) == len(header.split()) for row in result)
    return result


def clock(m):
    def approx(count):
        return 4*sum(Q((-1)**j, (2*j+1)*v**(2*j+1))
                     for j in range(count) for v in (2, 3))

    lo, hi = (Q((m*TICK)**2, 2)*approx(n)**2 for n in (48, 49))
    stamp = isqrt(lo.numerator//lo.denominator)
    assert stamp*stamp <= lo < hi < (stamp+1)**2
    return stamp


def pack(c):
    value = 0
    for digit in reversed(c):
        value = (value << BITS)+digit
    return value


def norm(value):
    out, bias = 0, 1 << (BITS-1)
    for _ in range(145):
        value += bias
        out += abs((value & (2*bias-1))-bias)
        value >>= BITS
    assert not value
    return out


def neighbors(g, k):
    return [S*g[j]+k*g[-1] for j in range(3)]+[S*g[-1]+k*sum(g[:3])]


def advance(left, k):
    # z is displacement, not full position. Local variable covers [0,1].
    z = [list(pair) for pair in left]
    fields = [[] for _ in z]
    for i in range(47):
        phi = [2*S*r[i]+sum(r[j]*r[i-j] for j in range(i+1)) for r in z]
        d = 256*S**3*(i+1)*(i+2)
        for r, u, x in zip(z, fields, neighbors(phi, k), strict=True):
            u.append(x)
            force = -S*x-sum(r[j]*u[i-j] for j in range(i+1))
            q, rem = divmod(force, d)
            r.append(q+int(rem*2 >= d))
    maximum = max(sum(map(abs, r)) for r in z)
    assert 5*maximum < S
    b6 = ceil(Q(maximum*10**6, S))
    data = [pack(r) for r in z]
    interaction = neighbors([x*(2*S+x) for x in data], k)
    error = 0
    for x, g, r in zip(data, interaction, z):
        dd = pack([j*(j-1)*r[j] for j in range(2, 49)])
        error += norm((S+x)*g+256*S**3*dd)
    next_left = [(sum(r), sum(j*u for j, u in enumerate(r))) for r in z]
    return next_left, b6, error, z[2]


def update(radii, step, defect, uncertainty):
    m, b = 10**6, step+100
    u = b*(2*m+b)
    den = (160*m*m-38*u)*m*S**3
    assert den > 0
    out = []
    for start, offset in zip(radii, (1, 1+uncertainty), strict=True):
        total = 160*m**3*S**3*start+35*(m+b)*u*offset*S**3+10*m**3*defect
        upper = -(-total//den)
        assert start <= upper and 40000*upper < 3*S
        out.append(upper)
    return out


def measurement(curves, start, end, nominal):
    stamp_a, stamp_b = start*16, end*16
    minima, maxima = [], []
    for i in range(stamp_a//TICK, stamp_b//TICK+1):
        a, b = max(stamp_a-i*TICK, 0), min(stamp_b-i*TICK, TICK)
        z, bounds = curves[i]
        lo = hi = z[-1]
        for val in z[-2::-1]:
            terms = (a*lo, a*hi, b*lo, b*hi)
            lo, hi = val+min(terms)//TICK, val-(-max(terms)//TICK)
        err = ceil(Q(4*bounds[0 if nominal else 1], 3))
        assert lo <= hi and lo-err > -S
        minima.append(lo-err)
        maxima.append(hi+err)
    tick = 10**12 if nominal else 10**9

    def scaled(z):
        return Q(tick*z*(2*S+z), S*S)
    return floor(scaled(min(minima))), ceil(scaled(max(maxima)))


def verify_case(key, reading, summary, intervals, details):
    m, s, t = key
    p, a, launch, setting = ((7, Q('.01'), 10**82, 10**83) if m == 13
                             else (23, Q('.05'), 10**30, 10**30))
    stamp = clock(m)
    c = 1-Q(p*p, m*m)
    squared = c*c*S*S/3
    k = isqrt(int(squared))
    assert k*k <= squared < (k+1)**2
    assert 1+3*Q(k, S) < Q('2.25') and c < Q(23, 32)
    state = []
    for sign in (s, t, 0, 0):
        target = (1+2*a*sign)*S*S
        raw = isqrt(int(target))
        assert raw*raw <= target < (raw+1)**2
        state.append((raw-S, 0))
    radii = (5, 5*(launch+1))
    curves = []
    worst = bmax = 0
    while len(curves)*TICK <= 16*(stamp+1+TICK):
        state, b, defect, poly = advance(state, k)
        radii = update(radii, b, defect, setting)
        worst = max(worst, defect)
        bmax = max(bmax, b)
        curves.append((poly, radii))
    degree = summary[5]
    assert 10**degree*worst <= S**4 < 10**(degree+1)*worst
    lo, hi = measurement(curves, stamp, stamp+1, True)
    radius = ceil(Q(radii[1]*10**12, S))
    assert summary == (*key, reading, bmax, degree, radius, lo, hi)
    projected = a*a*reading*1000
    miss = float(max(0, projected-hi, lo-projected))
    margins = []
    for j, row in zip(range(-128, 128), intervals, strict=True):
        first = stamp+j*TICK//128
        l, h = measurement(curves, first, first+TICK//128+1, False)
        assert row == (*key, j, l, h)
        margins.append((l, h) if s == t else (-h, -l))
    if details:
        print(key, "nominal vs 614 gap in 1e-12", miss, "T18", stamp,
              "steps", len(curves), "summary", summary, flush=True)
        print("endpoints", margins[0], margins[-1])
        for w in (26, 64):
            window = margins[128-w:128+w]
            print("ticks", w, "lower", min(l for l, h in window),
                  "upper", max(h for l, h in window))
        for noise in (0, 50000, 100000):
            good = sum(u > noise for u, v in margins)
            bad = sum(v < -noise for u, v in margins)
            central = 0
            while central < 128 and min(margins[127-central][0],
                                        margins[128+central][0]) > noise:
                central += 1
            print("noise", noise, "good bad unresolved central",
                  good, bad, len(margins)-good-bad, central)
    return margins


def verify(details):
    ref = ROOT/"tests614.csv"
    if not ref.exists():
        ref = ROOT.parent/"614-relay"/"tests.csv"
    prior = rows(ref, "m a6 e s t n position linear predicted read margin hit safe")
    tests = rows(ROOT/"tests.csv", "m s t read614 b6 defect radius12 lo12 hi12")
    controls = rows(ROOT/"controls.csv", "m s t j lo9 hi9")
    assert len(tests) == 5 and len(controls) == 1280
    assert 256*48**2*S**4+4*S**4 < 2**(BITS-1)
    assert Q(23, 32)+1 < Q('1.72')
    assert Q('2.25')+2*Q('1.72') < Q(19, 5)*Q(3, 2)
    assert 2*(1-Q(23, 32)) == Q(3, 4)**2
    assert Q(7, 4)**2 > 3 and 4*(2*Q('1.72')+1) < 25
    keys = [(13, s, t) for s, t in product((-1, 1), repeat=2)]+[(37, -1, -1)]
    results = []
    for j, key in enumerate(keys):
        m, s, t = key
        a6 = 10000 if m == 13 else 50000
        reading, = [r[9] for r in prior if r[:6] == (m, a6, 1, s, t, 1)]
        result = verify_case(key, reading, tests[j], controls[256*j:256*j+256], details)
        results.append(result)
    broad = min(l for g in results[:4] for l, h in g[64:192])
    fallback = min(l for g in results[:4] for l, h in g[102:154])
    late = min(h for l, h in results[3])
    challenge = max(h for l, h in results[4][102:154])
    print("margins broad narrow late stress", broad, fallback, late, challenge)
    print("prediction checks", broad > 100000, fallback > 50000, late < 0, challenge < -50000)
    print("616 verified", len(tests), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
