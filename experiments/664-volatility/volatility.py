"""Exact evidence for two flip rates. No simulated paths or labels."""

import csv
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 10**12
S, FAST = 1, 100  # out of 500
RATES = (S, FAST)
EMISSIONS = (((3, 2), (2, 3)), ((38, 32), (46, 64), (34, 16), (2, 8)))


def optima(symbols, n, start):
    """L1 distance of the two word laws by expanding a common prefix tree."""
    def distance(k, a, b, c, d):
        if not k:
            return abs(a+b-c-d)
        u, v = 499*a+b, a+499*b
        w, z = 400*c+100*d, 100*c+400*d
        return sum(distance(k-1, p*u, q*v, p*w, q*z) for p, q in symbols)
    den = sum(start)*(500*sum(p for p, _ in symbols))**n
    return F(1, 2)+F(distance(n, *start, *start), 4*den)


def overlap(symbols, n, known, g, h):
    total = sum(p+q for p, q in symbols)
    power = sum(F((p-q)**2, total*(p+q)) for p, q in symbols)
    decay = F(250-g, 250)*F(250-h, 250)
    mass, signed = 1, known
    for _ in range(n):
        mass, signed = mass+power*decay*signed, power*mass+decay*signed
    return mass


def upper(square):
    assert square >= 0
    p, q = square.numerator*SCALE**2, square.denominator*16
    y = isqrt(p//q)
    return min(SCALE, SCALE//2+y+int(y*y*q < p))


def tests():
    yield "n source known optimal upper".split()
    for n in (1, 2, 4, 8, 16, 32, 48, 64):
        for source, symbols in enumerate(EMISSIONS):
            scores = [None, None]
            if n <= (16, 8)[source]:
                scores[0] = optima(symbols, n, (1, 1))
                scores[1] = (optima(symbols, n, (1, 0))+optima(symbols, n, (0, 1)))/2
                assert scores[0] <= scores[1]
            for known, score in enumerate(scores):
                square = sum((1 if g == h else -1)*overlap(symbols, n, known, g, h)
                             for g in RATES for h in RATES)
                if score is not None:
                    assert (4*score-2)**2 <= square
                yield n, source, known, -1 if score is None else int(SCALE*score), upper(square)


def bit(schedule, initial):
    """Distribution of the even count and current law, using a fixed first law."""
    a, b = [initial], [1-initial]
    for i, hazard in enumerate(schedule):
        c, d = [0]*(i+2), [0]*(i+2)
        for j, (x, y) in enumerate(zip(a, b)):
            u = (500-hazard)*x+hazard*y
            v = (500-hazard)*y+hazard*x
            c[j] += 2*u
            c[j+1] += 3*u
            d[j] += 3*v
            d[j+1] += 2*v
        a, b = c, d
    den = 2500**len(schedule)
    assert sum(a)+sum(b) == den
    return F(sum(x+y for j, (x, y) in enumerate(zip(a, b)) if abs(2*j-64) >= 12), den)


def binomial(n, p):
    u, v = p.numerator, p.denominator
    return [comb(n, j)*u**j*(v-u)**(n-j) for j in range(n+1)]


def optimal_count(n, slow, fast):
    a, b = binomial(n, slow), binomial(n, fast)
    p, q = sum(a), sum(b)
    return F(sum(max(x*q, y*p) for x, y in zip(a, b)), 2*p*q)


def slow_call(m, k, old, new, mixed):
    bits = [old]*(m-(k+1)//2)+[mixed]*(k%2)+[new]*(k//2)
    law = [1]
    for p in bits:
        x, y = p.numerator, p.denominator-p.numerator
        law = [x*a+y*b for a, b in zip([0]+law, law+[0])]
    return F(sum(v*((8*j >= 3*m)+(8*j > 3*m)) for j, v in enumerate(law)), 2*sum(law))


def squares(old, new):
    a, mu = F(19, 20), F(1, 5)
    rho = F(250-old, 250)
    z = mu*(1-a)/(1-a*rho)
    v = ((1-a)**2+2*a*(1-a)*mu*rho*z)/(1-a*a)
    rho = F(250-new, 250)
    samples = []
    for t in range(1025):
        if t % 32 == 0:
            samples.append(v)
        z, v = (a*rho*z+(1-a)*mu,
                a*a*v+2*a*(1-a)*rho*mu*z+(1-a)**2)
    return samples


def controls():
    yield "m k bitS bitF optimal adjacent callSF callFS squareSF squareFS".split()
    ps, pf, sf, fs = [bit([g]*32+[h]*32, 1) for g, h in
                      ((S, S), (FAST, FAST), (S, FAST), (FAST, S))]
    for p, (g, h) in zip((ps, pf, sf, fs), ((S, S), (FAST, FAST), (S, FAST), (FAST, S))):
        seq = [g]*32+[h]*32
        assert p == bit(seq, 0) == bit([250]+seq[:0:-1], 1)
    adjacent = [F(1, 2)+F(250-g, 12500) for g in RATES]
    vs, vf = squares(S, FAST), squares(FAST, S)
    for m in (1, 2, 4, 8, 16):
        best = optimal_count(m, ps, pf)
        short = optimal_count(32*m, *adjacent)
        for k in range(2*m+1):
            u = slow_call(m, k, ps, pf, sf)
            v = slow_call(m, k, pf, ps, fs)
            if k == m and m % 2 == 0:
                assert u == v
            if k == 0:
                assert (u+1-v)/2 <= best
            data = (ps, pf, best, short, u, v, vs[k], vf[k])
            yield m, k, *(int(p*SCALE) for p in data)


if __name__ == "__main__":
    for name, rows in (("tests", tests()), ("controls", controls())):
        with (ROOT/(name+".csv")).open("w", newline="") as file:
            csv.writer(file, lineterminator="\n").writerows(rows)
