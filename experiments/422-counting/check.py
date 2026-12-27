"""Audit all entries by real-root counts and integer comparisons."""
import argparse
import hashlib
from fractions import Fraction
from itertools import product
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 10**20


def read(path, names, length, digest=None):
    payload = path.read_bytes()
    if digest is not None:
        assert hashlib.sha256(payload).hexdigest() == digest
    header, *data = payload.decode("ascii").splitlines()
    assert header == names and len(data) == length
    rows = [tuple(map(int, s.split(","))) for s in data]
    assert all(len(row) == names.count(",")+1 for row in rows)
    body = [header]+[",".join(map(str, row)) for row in rows]
    assert ("\n".join(body)+"\n").encode("ascii") == payload
    return rows


def polynomial(d, case):
    if case != 3:
        return [[0, -1, 1][case]]+[0]*(d-1)+[1]
    p = [1]
    for i in range(d, 0, -1):
        p = [a-i*b for a, b in zip([0]+p, p+[0])]
    return p


def derivative(p):
    return [j*p[j] for j in range(1, len(p))]


def sign(p, x):
    y = 0
    for c in reversed(p):
        y = y*x+c
    return (y > 0)-(y < 0)


def negative_remainder(f, g):
    r = list(f)
    while len(r) >= len(g):
        j = len(r)-len(g)
        a = Fraction(r[-1], g[-1])
        for i, c in enumerate(g):
            r[j+i] -= a*c
        while r and r[-1] == 0:
            r.pop()
    assert r
    return [-c for c in r]


def real_count(p, end):
    chain = [p, derivative(p)]
    while len(chain[-1]) > 1:
        chain.append(negative_remainder(*chain[-2:]))

    def variations(x):
        seq = [s for f in chain if (s := sign(f, x))]
        return sum(u != v for u, v in zip(seq, seq[1:]))
    return variations(-end)-variations(end)


def contacts(rows, misses):
    for i, row in enumerate(rows):
        d, case, left, right, count, total, changes, root_sum = row
        assert (d-1, case) == divmod(i, 4)
        p = polynomial(d, case)
        assert left == sign(p, -d-1) != 0 and right == sign(p, d+1) != 0
        roots = {}
        for x in range(-d, d+1):
            f = p
            while sign(f, x) == 0:
                f = derivative(f)
            if f is not p:
                roots[x] = len(p)-len(f)
        assert count == len(roots) == real_count(p if case else [0, 1], d+1)
        assert total == sum(roots.values()) and root_sum == sum(roots)
        assert changes == sum(m & 1 for m in roots.values())
        if (d-changes) % 2 or left*(-1)**changes != right:
            misses.append((d, case, "parity"))
        if case == 0 and list(roots.values()) != [d]:
            misses.append((d, case, "order"))
        if case == 3 and sorted(roots.values()) != [1]*d:
            misses.append((d, case, "splitting"))
        if case in [1, 2] and changes != (1 if d % 2 else [2, 0][case-1]):
            misses.append((d, case, "shift"))


def ratio_bounds(misses):
    p = BASE/"ratios.csv"
    if not p.exists():
        p = BASE.parent/"420-exits"/p.name
    rows = read(p, "case,slow,fast,lo20,hi20,n,double,gaplo48,gaphi48", 2,
                "c84911bf5a4829a0b8d6529c6b4301b271fb674d02a9b5022438dddb9bd6fdff")
    for case, row in enumerate(rows):
        assert row[:3] == [(0, 5, 3), (1, 3, 4)][case]
        lo, hi, n = row[3:6]
        assert UNIT < lo <= hi and n == lo//UNIT
        if not n*UNIT < lo <= hi < (n+1)*UNIT:
            misses.append((case, "integer part"))
    return [row[3:5] for row in rows]


def scales(rows, bounds, misses, details):
    orders = [1, 2, 3, 8, 16, 0]
    cases = [(p, q) for p, q in product(orders, repeat=2) if p+q]
    for case, (lo, hi) in enumerate(bounds):
        part = rows[case*35:case*35+35]
        equal = 0
        tied = []
        for pair, row in zip(cases, part):
            i, p, q, d, degree, factor, l, h, a, b, k = row
            assert (i, (p, q)) == (case, pair)
            assert d in pair and d > 0 and all(x == 0 or x >= d for x in pair)
            choices = []
            for order, num, den, upper, lower in (
                    (p, lo, UNIT, hi, UNIT), (q, UNIT, hi, UNIT, lo)):
                if order:
                    m = num//den+1
                    assert (m-1)*den <= num and upper < m*lower
                    choices.append(order+order*m-1)
            if len(choices) == 2 and choices[0] == choices[1]:
                tied.append(pair)
            assert degree == min(choices) and factor == 2*degree*degree*degree
            equal += (degree+1 == 2*d)
            for r, w in [(lo, l), (hi, h)]:
                assert w > 0 and w in (p*r, q*UNIT)
                assert (p == 0 or w <= p*r) and (q == 0 or w <= q*UNIT)
                if not (k-1)*UNIT <= 64*w < k*UNIT:
                    misses.append((i, p, q, w, "resolution"))
            assert a*h <= 10**50 < (a+1)*h
            assert (b-1)*l < 10**50 <= b*l
            assert (k-1)*UNIT <= 64*l < k*UNIT
            if case == 1 and k-1 != 64*d:
                misses.append((i, p, q, "imaginary K"))
            if case == 0 and (k-1 != 64*q if q else k <= 400000000000000):
                misses.append((i, p, q, "real K"))
        if equal != 20:
            misses.append((case, "minimum degree", equal))
        if tied != [[], [(2, 3)]][case]:
            misses.append((case, "degree tie", tied))
        if details:
            print("case, minimum degrees, ties, largest K", case, equal, tied,
                  max(row[-1] for row in part))


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    misses = []
    split = read(BASE/"contacts.csv", "d,case,left,right,distinct,total,changes,sum", 64)
    windows = read(BASE/"scales.csv", "case,dp,dq,d,D,factor,wlo20,whi20,invlo30,invhi30,K", 70)
    contacts(split, misses)
    if details:
        print("distinct roots, total orders, sign changes",
              *(sum(row[j] for row in split) for j in (4, 5, 6)))
    scales(windows, ratio_bounds(misses), misses, details)
    print("422 verified all 64 contacts and 70 bounds")
    print("422 misses", misses)


if __name__ == "__main__":
    main()
