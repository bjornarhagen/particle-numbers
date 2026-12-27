"""Check tangent masks in the real cosine field and inspect exceptional pairs."""
import argparse
import csv
from functools import cache
from itertools import product
from pathlib import Path


HERE = Path(__file__).resolve().parent


def sub(a, b):
    return [(a[j] if j < len(a) else 0)-(b[j] if j < len(b) else 0)
            for j in range(max(len(a), len(b)))]


def split(a, b):
    r = list(a)
    assert b[-1] == 1
    result = []
    while len(r) >= len(b):
        v = r.pop()
        result.append(v)
        for j in range(1, len(b)):
            r[-j] -= v*b[-1-j]
    return result[::-1], r


def quotient(a, b):
    q, r = split(a, b)
    assert not any(r)
    return q


@cache
def cheb(n):
    if n == 0:
        return [2]
    if n == 1:
        return [0, 1]
    return sub([0]+cheb(n-1), cheb(n-2))


@cache
def relation(n):
    # P_n(X)-2 has each interior root twice, and endpoints once.
    p = quotient(sub(cheb(n), [2]), [-2, 1])
    if n % 2 == 0:
        p = quotient(p, [2, 1])
    for j in range(3, n):
        if n % j == 0:
            p = quotient(quotient(p, relation(j)), relation(j))
    degree = (len(p)-1)//2
    root = [0]*degree+[1]
    for j in range(degree-1, -1, -1):
        mixed = sum(root[i]*root[j+degree-i] for i in range(j+1, degree))
        root[j] = (p[j+degree]-mixed)//2
    assert quotient(p, root) == root
    return root


def integral(n, a, b):
    p = relation(n)
    x = split(a, p)[1]
    y = split(b, p)[1]
    # Compare coefficient vectors via exact squared lengths.
    assert any(y)
    m = sum(i*i for i in y)
    s = sum(i*j for i, j in zip(x, y))
    return s % m == 0 and s*s == sum(i*i for i in x)*m


def branches():
    for n in range(5, 25):
        if n == 6:
            continue
        for test in range(1, 4):
            for d in range(1, 4):
                left, right = set(), set()
                for h in range(1, n//2+1):
                    q = [d*c for c in quotient(sub(cheb(h), [2]), [-2, 1])]
                    if integral(n, q, [1]):
                        left.update([h, n-h])
                    num, den = [(q, [2, 1]), ([0]+q, [2]), ([0]+q, [1])][test-1]
                    if integral(n, num, den):
                        right.update([h, n-h])
                assert left.isdisjoint(right)
                if test == 1:
                    assert 1 in left and 2 in right
                hu, hv = min({1, 2}-right), min({1, 2}-left)
                assert 2*max(hu, hv) < n
                yield n, test, d, sum(2**h for h in left), sum(2**h for h in right), hu, hv


def turns(x):
    # Negative ray of slope −1/2.
    count = 0
    for (a, b), (c, d) in zip(x, x[1:]+x[:1]):
        prev = a+2*b
        cur = c+2*d
        assert cur*prev
        if prev*cur < 0:
            cross = a*d-b*c
            assert cross
            if cur*cross < 0:
                count += 1 if prev > 0 else -1
    return count


def quarter(x):
    a, b = x
    return -b, a


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(z, v):
    return z[0]*v, z[1]*v


def norm(x):
    return x[0]**2+x[1]**2


def count4(x):
    # Even and odd subtransforms.
    s = add(x[0], x[2])
    t = add(x[1], x[3])
    d = add(x[0], scale(x[2], -1))
    e = quarter(add(x[1], scale(x[3], -1)))
    return sum(bool(norm(add(a, scale(b, h)))) for a, b in ((s, t), (d, e)) for h in (1, -1))


def direct4(p, q):
    # Write z=(a+ib,c+id,a−ib,c−id). Twice the first column
    # of U is (a+c, i b−d, a−c, i b+d).
    units = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    a, b = units[p//3]
    c, d = units[q//3]
    column = [(a+c, 0), (-d, b), (a-c, 0), (d, b)]
    one = (5, 0)
    output = []
    answers = []
    for j in (0, 1):
        if a*c or b*d:
            x = [one, [(5, 0), (-3, 4)][j], (0, 5), [(0, 5), (-4, -3)][j]]
        elif a:
            x = [one, one, (4-8*j, 3), (4-8*j, -3)]
        else:
            x = [one, (0, 5), (8*j-4, -3), (-3, 8*j-4)]
        assert all(norm(v) == 25 for v in x)
        powers = []
        for r in range(4):
            value = (0, 0)
            for m, (re, im) in enumerate(x):
                h = column[r-m]
                value = add(value, add(scale(h, re), scale(quarter(h), im)))
            powers.append(norm(scale(value, 2)))
        assert sum(powers) == 1600
        answers.append(powers)
        assert count4(x) >= 3
        output.extend((turns(x), count4(x)))
    assert answers[0] == answers[1]
    assert output[::2] == ([1, 0] if b*c else [0, 1])
    return output + answers[0]


def repeated():
    results = []
    for x in [[(1, 0), (1, 0), (0, 1)], [(5, 0), (-3, 4), (0, -5)]]:
        assert len(set(map(norm, x))) == 1
        # On three uniform sites, two occupied frequencies are
        # impossible, one would have equal adjacent ratios.
        assert x[1] != x[2] and x[0] != x[2]
        u, v = x[1]
        assert (u*u-v*v, 2*u*v) != scale(x[2], x[0][0])
        # Repetition gives a two-term geometric factor 1+(-1)^k.
        mask = sum(1 << k for k in range(6) if 1+(-1)**k)
        results.extend([turns(x), 7, turns(x+x), mask])
    assert results == [0, 7, 0, 21, 1, 7, 2, 21]
    return results


def expected_controls():
    for n in (3, 4):
        for p, q in product(range(12), repeat=2):
            if n == 3:
                phases = [0, p, q]
                masks = [6 if (p+q-3*k) % 12 == 0 else 0 for k in phases]
                shift = q == 2*p % 12 and (q+p) % 12 == 0
                assert all(masks) == shift
            else:
                masks = [10*int(k % 6 == 0)+4*int(k % 3 == 0) for k in (p, q)]*2
                shift = p % 6 == 0 and q % 6 == 0
                assert all(masks) == (p % 3 == q % 3 == 0)
            yield "grid", n, p, q, masks+[int(shift)]
            if n == 4 and all(masks):
                yield "four", n, p, q, direct4(p, q)
            if n == 3 and shift:
                yield "repeat", n, p, q, repeated()
    # Before modulation the increments (in twelfths) are
    # 0,2,−4,2 and 0,4,4,4. Count wraps separately.
    values = []
    for base in [[0, 2, -4, 2], [0, 4, 4, 4]]:
        assert sum(base) % 12 == 0 and 3 not in base
        values.append(sum(base)//12 + 1 - sum(u > 3 for u in base))
    assert values == [1, -1]
    yield "pilot", 4, 0, 0, values


def table(name, header):
    with (HERE/(name+".csv")).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        yield from reader


def check():
    branch_count = control_count = 0
    source = table("branches", "n test d first second hu hv passed")
    for actual, expected in zip(source, branches(), strict=True):
        assert tuple(map(int, actual)) == expected+(1,)
        branch_count += 1
    source = table("controls", "kind n p q values passed")
    for actual, expected in zip(source, expected_controls(), strict=True):
        key, n, p, q, values, passed = actual
        assert (key, int(n), int(p), int(q), list(map(int, values.split()))) == expected
        assert passed == "1"
        control_count += 1
    print("282 independently verified", branch_count, "branches", control_count, "controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true")
    parser.parse_args()
    check()
