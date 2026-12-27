"""Independent squared-slope reconstruction and early-clock bounds."""

import argparse
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 2**250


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
    return isqrt(y[0]*SCALE), isqrt(y[1]*SCALE)+1


def arc(q):
    y = frac(0)
    for j in range(110):
        old, y = y, plus(y, frac((-1)**j, (2*j+1)*q**(2*j+1)))
    return y[0], old[1]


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


def bounds(pi):
    s = Q(1, 10**6)
    h = 2*s
    assert inside(pi, "3.141", "3.142")
    low, high = Q(3141, 1600)-s, Q(3142, 1600)
    assert low > Q(196, 100) and high*(Q(2, 5)+s/4) < Q(4, 5)
    # Uniform error in y and then in J.
    assert 5*(17+25) < 4*64 and 17+3*25 < 6*16
    assert h*(1+2*h) < Q(1, 100)
    assert Q(17, 384)+h/128 < Q(1, 20)
    assert 1+17*h/8 < Q(101, 100) and 606+50 < 700
    assert Q(1, 20)+Q(1, 24)+Q(7, 2) < Q(18, 5)
    assert Q(18, 5)*h**3 < Q(1, 100)
    assert 204*36+1000*h/64 < 8000
    # Series and sensitivity with respect to (p*t)^2.
    v = Q(4, 5)
    assert 1-v*v/6 > Q(89, 100)
    assert 9*100 < 32*29 and Q(5, 192)+Q(5, 48) < Q(14, 100)
    assert 1-v*v/2-h-Q(29, 100)*h*h > Q(67, 100)
    assert 1+h+Q(29, 100)*h*h < Q(101, 100)
    assert h/6+Q(14, 100)*h*h < Q(1, 1000)
    assert 2*67*444*low**2 > 225000
    assert 2*101*501*4 < 410000
    assert Q(1, 1000)+64*s < Q(9, 8000)
    assert Q(1, 2000) < Q(34*15, 10**6)
    assert 1850+34 < 2000 and Q(5, 8)**6*Q(11, 32)**2*Q(12, 5) < Q(131, 1000)**2
    assert 4000-1310-34 > 2600 and 625+5 < 676
    # Small-count comparisons and remainder in the low-order expansion.
    assert Q(225*192, 10**6) > 128*s and 41*48+128000*s < 2000
    assert h/24+Q(1, 6)+Q(14, 100)*h < Q(17, 100)
    assert Q(17, 100)*Q(204, 100)+1+h/4 < 2
    assert Q(48, 100)*high**2+2*h+160*s < Q(186, 100)
    assert Q(241, 10000)*low**2 > 160*s and 64*s < Q(1, 10000)


def model(t):
    # Factor the leading term and integrate the two force harmonics separately.
    tt = square(t)

    def evaluate(slope2, force=True):
        if slope2 == frac(0):
            x, q, response = frac(1), frac(1), frac(1, 32)
        else:
            v = times(t, radical(slope2))
            assert inside(v, 0, ".8")
            s, x = sincos(v)
            q = divide(s, v)
            triple = plus(times(x, plus(square(x), minus(square(s)))),
                          minus(times(frac(2), x, square(s))))
            shifted = divide(plus(x, minus(triple)), times(frac(32), square(v)))
            response = plus(times(q, frac(5, 32)), minus(shifted))
        amp = plus(x, minus(times(t, q)))
        return square(plus(amp, times(tt, response)) if force else amp)

    return evaluate


def read(F, numerator, N, b):
    # numerator is a local turn count in hundredths.
    signal = F(frac(numerator**2, 250**2))
    reply = plus(signal, frac(9*b, 10000*N*N))
    top = frac((8*N+5)**2, 400)
    if reply[0] > F(frac(0))[1]:
        return frac(0), 1
    if reply[1] < F(top)[0]:
        return radical(top), 1
    assert F(top)[1] < reply[0] <= reply[1] < F(frac(0))[0]
    lo, hi = 0, top[1]
    for _ in range(129):
        mid = (lo+hi)//2
        y = F((mid, mid))
        if y[0] > reply[1]:
            lo = mid
        else:
            assert y[1] < reply[0]
            hi = mid
    return radical((lo, hi)), 0


def count(x):
    lo, hi = ((a+SCALE//2)//SCALE for a in x)
    assert lo == hi
    return lo


def test_rows(N, F):
    counts = (1, 1, 2, 832040, N-1, N, 0, 0, 1)
    plus_two, minus_two = (52, -26, -26), (-52, 26, 26)
    shifts = ((-30,)*3, plus_two, minus_two, (0,)*3, (30,)*3, plus_two,
              (52, -52)*2, (0,)*4, (-52, 52)*2)
    for a, (n, sh) in enumerate(zip(counts, shifts)):
        sites = len(sh)
        values = [abs(n*100+v) for v in sh]
        for b in (-1, 0, 1):
            if b:
                cache = {z: read(F, z, N, b) for z in set(values)}
                slopes = [cache[v][0] for v in values]
                clipped = sum(cache[v][1] for v in values)
                total = times(plus(*slopes), frac(5, 2*sites))
                raw = count(total)
                check = plus(total, frac(-65, 100))
                assert check[0] > 0 or check[1] < 0
                answer = 0 if sites == 4 and check[1] < 0 else raw
                avg = scaled(plus(total, frac(-n)))
                first = scaled(plus(times(slopes[0], frac(5, 2)), frac(-n)))
            else:
                clipped = 0
                total = Q(sum(values), 100*sites)
                raw = round(total)
                answer = 0 if sites == 4 and total < Q(65, 100) else raw
                avg = ((total-n)*10**9)//1
                first = (values[0]-100*n)*10**7
            yield (N, a, b, sites, n, avg, first, answer, raw, clipped)


def control(N, t, F):
    shifted = model(plus(t, frac(-1, N*N)))
    pairs = [(F(frac(592**2, 10**6)), F(frac(608**2, 10**6))),
             (F(frac(608**2, 10**6)), F(frac(592**2, 10**6))),
             (F(frac(4, 25)), F(frac(16, 25))),
             (F(frac(4, 25)), shifted(frac(16, 25))),
             (F(frac(49, 625)), F(frac(1, 25), False))]
    return [times(frac(N*N), plus(left, minus(right))) for left, right in pairs]


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    tests = table("tests.csv", "N a b sites n average first call raw clips", 81)
    controls = table("controls.csv", "N left right pure clock force", 3)
    pi = times(frac(4), plus(arc(2), arc(3)))
    bounds(pi)
    misses = []
    for N in (10**6, 2*10**6, 10**8):
        t = times(frac(5, 8*N), pi)
        F = model(t)
        for row in test_rows(N, F):
            assert row == next(tests)
            _, a, b, _, n, _, _, answer, raw, clips = row
            if answer != n or raw != (1 if a == 6 else n) or clips != (4 if (a, b) == (7, 1) else 0):
                misses.append(("reading", N, a, b))
            if details and N == 10**6:
                print("472 reading", *row)
        values = control(N, t, F)
        row = (N, *map(scaled, values))
        assert row == next(controls)
        windows = [(73, 75), (-75, -73), (1840, 1860), (-160, -140), (92, 94)]
        for x, (lo, hi) in zip(values, windows):
            if not inside(x, Q(lo, 1000)+Q(128, N), Q(hi, 1000)-Q(128, N)):
                misses.append(("control", N, lo))
        if details:
            print("472 controls", *row)
    print("472 verified scalar guards, 81 stress rows and 3 sets of controls.")
    print("472 forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
