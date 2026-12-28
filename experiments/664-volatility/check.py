"""Independent backward likelihoods, two-chain bounds and relative sign counts."""

import argparse
import csv
from collections import Counter
from fractions import Fraction as R
from itertools import product
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIT = 10**12
S, F = R(1, 500), R(1, 5)
PAIRS = list(product((0, 1), repeat=2))


def observation(full):
    result = []
    for counts in ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4)):
        symbols = Counter()
        for label in (-1, 0, 1):
            for noise, weight in enumerate(counts, -2):
                value = abs(label-noise)
                symbols[value if full else value % 2] += weight
        assert sum(symbols.values()) == 120
        result.append(symbols)
    return tuple((result[0][i], result[1][i]) for i in range(len(result[0])))


def backward(n, alphabet):
    # Likelihoods of each suffix given its preceding state, denominator 60000^n.
    normal = unknown = known = 0
    stack = [(n, 1, 1, 1, 1)]
    while stack:
        k, s0, s1, f0, f1 = stack.pop()
        if k == 0:
            normal += s0+s1+f0+f1
            unknown += max(s0+s1, f0+f1)
            known += max(s0, f0)+max(s1, f1)
        else:
            for a, b in alphabet:
                s, t, u, v = a*s0, b*s1, a*f0, b*f1
                stack.append((k-1, 499*s+t, s+499*t, 400*u+100*v, 100*u+400*v))
    assert normal == 4*60000**n
    return R(unknown, normal), R(known, normal)


def transitions(hazard):
    return [[hazard if old != current else 1-hazard for current in (0, 1)] for old in (0, 1)]


def dual(n, symbols, revealed, first, second):
    p = transitions(first)
    q = transitions(second)
    w = [sum(R(row[i]*row[j], 60*sum(row)) for row in symbols) for i, j in PAIRS]
    matrix = [[w[k]*p[r][i]*q[s][j] for r, s in PAIRS] for k, (i, j) in enumerate(PAIRS)]
    law = [R(int(i == j), 2) if revealed else R(1, 4) for i, j in PAIRS]
    for _ in range(n):
        law = [sum(x*y for x, y in zip(line, law)) for line in matrix]
    return sum(law)


def ceiling(moment):
    assert moment >= 0
    lo, hi = UNIT//2-1, UNIT
    while hi-lo > 1:
        mid = (lo+hi)//2
        if R((4*mid-2*UNIT)**2, UNIT**2) < moment:
            lo = mid
        else:
            hi = mid
    return hi


def tests():
    for n in (1, 2, 4, 8, 16, 32, 48, 64):
        for full in (0, 1):
            symbols = observation(full)
            exact = backward(n, symbols) if len(symbols)**n <= 65536 else None
            for revealed in (0, 1):
                ss, ff, sf = [dual(n, symbols, revealed, a, b) for a, b in
                              ((S, S), (F, F), (S, F))]
                second = ss+ff-2*sf
                limit = ceiling(second)
                if exact:
                    assert (4*exact[revealed]-2)**2 <= second
                yield n, full, revealed, int(UNIT*exact[revealed]) if exact else -1, limit


def relative(rates, cut):
    # The running sum, multiplied by the current hidden sign.
    a = observation(False)[0][0]
    states = {0: 1}
    den = 1
    for rate in rates:
        after = Counter()
        for z, mass in states.items():
            for flip, prob in ((1, 1-rate), (-1, rate)):
                weight = mass*prob.numerator
                after[flip*z+1] += a*weight
                after[flip*z-1] += (120-a)*weight
        states = after
        den *= rate.denominator*120
    assert sum(states.values()) == den
    return R(sum(w for z, w in states.items() if abs(z) >= cut), den)


def repeated(n, chance):
    weights = [1]
    p, q = chance.numerator, chance.denominator-chance.numerator
    for _ in range(n):
        weights = [q*weights[0]]+[x*p+y*q for x, y in zip(weights, weights[1:])]+[p*weights[-1]]
    assert sum(weights) == chance.denominator**n
    return weights


def choose(n, u, v):
    a, b = repeated(n, u), repeated(n, v)
    p, q = sum(a), sum(b)
    return 1-R(sum(min(x*q, y*p) for x, y in zip(a, b)), 2*p*q)


def chance(m, k, old, new, between):
    groups = [(m-(k+1)//2, old), (k//2, new), (k%2, between)]
    terms = [[comb(n, j)*p.numerator**j*(p.denominator-p.numerator)**(n-j)
              for j in range(n+1)] for n, p in groups]
    numerator = total = 0
    for (i, x), (j, y), (l, z) in product(*(enumerate(law) for law in terms)):
        mass = x*y*z
        total += mass
        delta = 8*(i+j+l)-3*m
        numerator += mass*(1 if delta == 0 else 2 if delta > 0 else 0)
    return R(numerator, 2*total)


def stationary(h):
    a = R(19, 20)
    t = a*(1-2*h)
    return (1-a)/(1+a)*(1+R(2, 25)*t/(1-t)), R(1, 100)/(1-t)


def transient(old, new, steps):
    vo, zo = stationary(old)
    vn, zn = stationary(new)
    decay = R(361, 400)
    base = R(19, 20)*(1-2*new)
    mix = (decay**steps-base**steps)/(decay-base)
    return vn+(vo-vn)*decay**steps+R(1, 50)*base*(zo-zn)*mix


def controls():
    p, q = relative([S]*64, 12), relative([F]*64, 12)
    u, v = relative([S]*32+[F]*32, 12), relative([F]*32+[S]*32, 12)
    r, s = relative([S]*2, 2), relative([F]*2, 2)
    for m in (1, 2, 4, 8, 16):
        opt, adj = choose(m, p, q), choose(32*m, r, s)
        for k in range(2*m+1):
            a, b = chance(m, k, p, q, u), chance(m, k, q, p, v)
            if not k:
                assert (a+1-b)/2 <= opt
            row = (p, q, opt, adj, a, b, transient(S, F, 32*k), transient(F, S, 32*k))
            yield m, k, *(UNIT*t.numerator//t.denominator for t in row)


def verify(name, header, expect, details):
    with (HERE/name).open(newline="") as file:
        rows = csv.reader(file)
        assert next(rows) == header.split()
        count = 0
        for values, row in zip(expect, rows, strict=True):
            assert values == tuple(map(int, row)), (values, row)
            if details and (name == "tests.csv" or values[1] in (0, 1, values[0])):
                print(*values)
            count += 1
        print("664 verified", count, name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    verify("tests.csv", "n source known optimal upper", tests(), details)
    verify("controls.csv", "m k bitS bitF optimal adjacent callSF callFS squareSF squareFS",
           controls(), details)
