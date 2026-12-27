"""Independent check of first-return heights using the shifted sine and cosine."""

import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 2**302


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


def square(x):
    return times(x, x)


def arc(q):
    y = frac(0)
    for j in range(156):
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


def divide(a, b):
    assert b[0] > 0
    return times(a, (SCALE**2//b[1], -(-SCALE**2//b[0])))


def decay(v):
    assert 0 < v[0] <= v[1] < SCALE//100000
    term = total = frac(1)
    for j in range(1, 20):
        term = times(term, v, frac(1, j))
        total = plus(total, term)
    # Remaining tail costs less than one more copy of the last term.
    return divide(frac(1), (total[0], total[1]+term[1]))


def simulate(p, pi):
    x = frac(p.denominator, p.numerator)
    tan = divide(times(frac(5), x), plus(frac(4), minus(square(x))))
    assert 0 < tan[0] <= tan[1] < SCALE//100000
    z = minus(square(tan))
    power = tan
    angle = frac(0)
    for j in range(12):
        prev, angle = angle, plus(angle, times(power, frac(1, 2*j+1)))
        power = times(power, z)
    offset = angle[0], prev[1]
    s, c = sincos(offset)
    q = plus(pi, minus(offset))
    factor = decay(times(q, x, frac(1, 2)))
    return times(factor, square(plus(c, times(x, s))))


def ints(v, places=0):
    adjust = 0 if places else SCALE//2
    a, b = [(x*10**places+adjust)//SCALE for x in v]
    assert a == b
    return a


def verify(pi):
    delta = Q(1, 399999)
    t = 5*delta
    assert t < Q(13, 10**6) and 1+t+2*t*t < Q(101, 100)
    assert 17+3*25 < 6*16 and 1+17*t/8 < Q(101, 100)
    assert Q(17, 384)+t/128 < Q(1, 20)
    cost = Q(1, 20)+Q(1, 24)+Q(7, 2)
    assert cost < Q(18, 5) and cost*Q(51, 25)+t/64 < 8
    assert 2+2*delta+delta*delta < 3
    assert 2+delta+5*(1+delta)**2/2+3*delta+1000*delta**2 < 6
    assert 6000*delta < 1
    for angle, lo, hi in [(4, 84, 85), (6, 67, 69), (9, 38, 40), (12, 12, 14)]:
        # Half-angle formula.
        c2 = plus(frac(1), sincos(frac(angle, 5))[1])
        assert 2*lo*SCALE < 100*c2[0] <= 100*c2[1] < 2*hi*SCALE
    assert Q(6, 5)+5*delta/4 < Q(1201, 1000)
    assert sincos(frac(1201, 1000))[1][0]*10 > 3*SCALE
    assert 1-Q(1201, 1000)**2/6 > Q(7, 10)
    assert (1-t/2)*2*Q(3, 10)*Q(7, 10) > Q(2, 5)
    assert 1000+Q(15, 4)+45*delta/4 < 1005
    assert Q(65, 384) < Q(18, 100)
    lower, upper = Q(157, 100), Q(1571, 1000)
    assert 2*SCALE*lower < pi[0] < pi[1] < 2*SCALE*upper
    assert upper**2/2+Q(25, 16) < Q(14, 5)
    assert upper**3/6+upper*(Q(5, 8)+Q(15, 16))+2*delta < 4
    assert upper+1100*delta**2 < Q(158, 100)
    ratio = Q(1000001, 1000000)
    assert 1+delta/4 < ratio and (Q(158, 100)*ratio)**2 < 4
    assert 1100*delta+ratio*ratio/125 < Q(11, 1000)
    assert (Q(11, 1000)+Q(282, 100)**2*delta/(lower-3*delta))/lower < Q(72, 10000)
    assert 5*(18500+125+720) < 2*48400
    assert lower/ratio**2-6*delta > Q(155, 100)
    assert 16*155 > 2200*delta*10**5
    assert 2*(1+2*delta)**2+Q(5, 2)*(1+2*delta)**2 < Q(451, 100)
    assert Q(451, 250)+2000*delta < Q(181, 100)
    assert 181*25*ratio**2 < 6*2*400
    assert 1005*ratio**3*delta < Q(1, 250)


def observations(pi, n, a, b):
    half = times(pi, frac(1, 2))
    correction = times(frac(5, 2), plus(times(half, frac(1, 2)), divide(frac(25, 16), half)))
    shifts = [(0, 0), (52, -26), (-52, 26), (30, 30), (-30, -30)]
    counts = []
    for rd in shifts[a]:
        p = Q(100*n+rd, 250)
        gap = plus(frac(1), minus(simulate(p, pi)), frac(-b, 40*n**2))
        raw = divide(times(frac(5, 4), pi), gap)
        counts.append(plus(raw, minus(correction), frac(-n)))
    first, other = counts
    avg = times(plus(first, other, other), frac(1, 3))
    row = (n, a, b, ints(avg, 9), ints(first, 9), n+ints(avg), n+ints(first),
           n+ints(plus(avg, correction)))
    return row, 1000*max(map(abs, avg)) < 308*SCALE


def endpoints(pi, n):
    values = []
    good = True
    extra = Q(2010*125, 8*n)
    for shift, left, right in [(48, -20, -12), (52, 12, 20), (0, -397, -388)]:
        small = simulate(Q(100*n+shift, 250), pi)
        large = simulate(Q(100*n+100-shift, 250), pi)
        gap = times(frac(n*n), plus(small, minus(large)))
        values.append(ints(gap, 9))
        good &= (Q(left, 100)+extra)*SCALE < gap[0] and gap[1] < (Q(right, 100)-extra)*SCALE
    bits = (20*n**2-1).bit_length()
    return (n, *values, bits), good and (n != 10**6 or bits == 45) and (n != 10**18 or bits > 120)


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    tests = table("tests.csv", "n a b shift first call alone naive", 75)
    controls = table("controls.csv", "n left right pure bits", 5)
    pi = times(frac(4), plus(arc(2), arc(3)))
    verify(pi)
    misses = []
    for n in [1000000, 1346269, 102334155, 10**12, 10**18]:
        for a in range(5):
            for b in range(-1, 2):
                row, good = observations(pi, n, a, b)
                assert next(tests) == row
                forecast = n, n+(0, 1, -1, 0, 0)[a], n+(4, 4, 4, 5, 4)[a]
                if not good or row[-3:] != forecast:
                    misses.append(("estimate", n, a, b))
                if details and n in (10**6, 10**18):
                    print("482 estimate", *row)
        row, good = endpoints(pi, n)
        assert row == next(controls)
        if details:
            print("482 controls", *row)
        if not good:
            misses.append(("controls", n))
    print("482 verified scalar guards, 75 estimates and 5 controls. Forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
