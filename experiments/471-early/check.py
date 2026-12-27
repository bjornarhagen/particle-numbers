"""Replay the early picture by an arctangent and a quadratic inverse."""

import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 2**164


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
    def bracket(x):
        lo, hi = 0, 8*SCALE
        target = x*SCALE
        assert 0 < target < hi**2
        while hi-lo > 1:
            u = (lo+hi)//2
            if u*u < target:
                lo = u
            else:
                hi = u
        return lo, hi

    return bracket(y[0])[0], bracket(y[1])[1]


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


def scaled(x, places=9):
    a, b = (v*10**places//SCALE for v in x)
    assert a == b
    return a


def inside(x, lo, hi):
    return Q(lo)*SCALE < x[0] <= x[1] < Q(hi)*SCALE


def verify_guards(pi):
    N = 2000000
    k = N//5
    # Extremal values of scaled time Nt and slope p/N.
    assert inside(pi, "3.141", "3.142")
    A, B = Q(3141, 1000)*Q(5, 8)-Q(5, N), Q(3142, 1000)*Q(5, 8)+Q(5, N)
    L, H = Q(1, 5)-Q(1, 4*N), Q(2, 5)+Q(1, 4*N)
    assert 0 < A < B < 2
    assert 26+16*Q(81001, k) < 32
    assert 50+B*B/8+Q(5, 4)/L < 57
    assert 39 < 100*(A*L-1/(N*L)) < 100*(B*H+1/(N*L)) < 79
    assert 3141 > 780+1580 and 6*780*10**6-780**3 > 6*700*10**6
    assert 70*(A-1/(N*L**2)) > 135 and B+1/(N*L**2) < 2
    assert 2500*(Q(1, 100)+Q(57, N)) < 19*Q(27, 20)
    # g and e bounds for the sampled derivative, and derivative norms.
    v, a = Q(6, 5), Q(3, 32)
    assert v*v > 3*a and 128*Q(2, 4**3) == 4 and 128*a/4 == 3
    assert (1/(v*v+a)**2+Q(5, 48)/v**4) < Q(128, 125)**2/2
    assert 1/(v**3+a*v)+Q(1, 54)/v**3 < Q(177*3141, 10**6)
    assert 2*19+5*(177+8) < 1000
    assert Q(N, N-1) < Q(1001, 1000)
    assert Q(2, 5)+Q(1, 4*N)+Q(85, 32*N**2) < Q(401, 1000)
    assert 4004+2500+1604+Q(100010000, N) < 10000
    for freq, mag in ((Q(4, 5), Q(26, 125)), (Q(6, 5), Q(3, 25))):
        s, z = mag*mag, freq*freq
        bounds = (s, s*(s+z), s*(9*z*s+(z+s)**2),
                  max((s*s+4*z*s)**2, 9*z*z*s*s)+z*s*(z+6*s)**2)
        assert 16*max(bounds) < 1
    assert N*135*16 > 114*100000 and 3142+Q(496000, N) < 3200
    assert 3142+Q(40000, N)+Q(425000, 8*N*N) < 3160
    assert 147*N > 114000
    assert 57*1000 < N and 520-19 > 500


def model(t):
    c = plus(frac(-7, 4), times(t, frac(17, 32)), times(frac(3, 4), attenuation(t)))

    def evaluate(p):
        z = plus(times(p, t), minus(divide(c, p)))
        assert inside(z, ".39", ".79")
        cosine = sincos(times(frac(2), z))[1]
        return times(frac(1, 2), plus(frac(1), cosine))

    return evaluate, c


def invert(t, c, pi, y):
    # z=atan(sqrt((1-y)/y)). Center the arctangent at pi/4.
    tan = radical(divide(plus(frac(1), minus(y)), y))
    u = divide(plus(tan, frac(-1)), plus(tan, frac(1)))
    assert inside(u, "-.43", ".43")
    v = minus(square(u))
    power = total = frac(1)
    for j in range(1, 58):
        power = times(power, v)
        last, total = total, plus(total, times(power, frac(1, 2*j+1)))
    angle = plus(times(pi, frac(1, 4)), times(u, (total[0], last[1])))
    disc = plus(square(angle), times(frac(4), t, c))
    return divide(plus(angle, radical(disc)), times(frac(2), t))


def count(x):
    lo, hi = ((a+SCALE//2)//SCALE for a in x)
    assert lo == hi
    return lo


def fib(j):
    a, b = 0, 1
    for bit in bin(j)[2:]:
        a, b = a*(2*b-a), a*a+b*b
        if bit == '1':
            a, b = b, a+b
    return a


def trial(pi, t, F, c, j, N, a, b):
    # Slopes in turns differ from physical slopes by the factor R.
    n = (N//2, N//2+1, N//2+2, N-1, N)[a]
    shifts = [(0, 0, 0), (52, -26, -26), (-52, 26, 26),
              (30, 30, 30), (-30, -30, -30)][a]
    if not b:
        avg, first = Q(sum(shifts), 300), Q(shifts[0], 100)
        return (j, a, b, n, (avg*10**9)//1, (first*10**9)//1, n+round(avg), n+round(first))
    local = []
    for bias in shifts:
        p = frac(100*n+bias, 250)
        report = plus(F(p), frac(9*b, 1000*N))
        result = invert(t, c, pi, report)
        assert inside(result, Q(N, 5)-Q(1, 4), Q(2*N, 5)+Q(1, 4))
        local.append(times(frac(5, 2), result))
    whole = times(frac(1, 3), plus(*local))
    avg, first = plus(whole, frac(-n)), plus(local[0], frac(-n))
    return (j, a, b, n, scaled(avg), scaled(first), count(whole), count(local[0]))


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    tests = table("tests.csv", "j a b n average first call alone", 90)
    controls = table("controls.csv", "j N left right pure clock", 6)
    pi = times(frac(4), plus(arc(2), arc(3)))
    verify_guards(pi)
    misses = []
    for j in (31, 32, 38, 39, 40, 41):
        N = 2*fib(j)
        t = times(frac(5, 8*N), pi)
        F, c = model(t)
        for a in range(5):
            for b in (-1, 0, 1):
                row = trial(pi, t, F, c, j, N, a, b)
                assert next(tests) == row
                n, avg, _, call, alone = row[3:]
                expected = (0, 1, -1, 0, 0)[a]
                if abs(avg) >= 320000000 or call != n or alone-n != expected:
                    misses.append(("stress", j, a, b))
                if details and j in (31, 41):
                    print("471 stress", *row)

        before, _ = model(plus(t, frac(-5, N*N)))
        left, right = [], []
        for z in (24, 26, 0, 0):
            left.append(F(frac(25*N+z, 125)))
            other = before if len(left) == 4 else F
            right.append(other(frac(25*N+50-z, 125)))
        gaps = [times(frac(N), plus(x, minus(y))) for x, y in zip(left, right)]
        saved = (j, N, *map(scaled, gaps))
        assert next(controls) == saved
        for x, (lo, hi) in zip(gaps, [(21, 23), (-23, -21), (550, 560), (-160, -150)]):
            if not inside(x, Q(lo, 1000)+Q(114, N), Q(hi, 1000)-Q(114, N)):
                misses.append(("control", j, lo))
        if details:
            print("471 paired controls", *saved)
    print("471 verified scalar bounds, derivatives, 90 stress rows and 6 paired controls.")
    print("471 forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
