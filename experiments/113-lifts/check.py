"""Check lift distributions from base windows, endpoint counts and divisors."""
from collections import Counter
import csv
from math import gcd
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def inputs(name):
    if name in ("original", "before", "after"):
        x, y = {0, 1, 2, 5, 6, 8}, {0, 1, 4, 6, 7, 8}
        if name != "original":
            x, y = set(range(12))-x, set(range(12))-y
        return 12, 2, x, y
    if name in ("square", "threshold"):
        x, y = [{2*i for i in a} | {7} for a in ((0, 1, 3, 4), (0, 1, 2, 5))]
        return 16, 18, x, y
    if name == "mirror":
        return 27, 18, {0, 1, 3}, {0, 2, 3}
    assert name == "golden"
    return 18, 18, {0, 3, 4, 5, 9, 10, 11, 13, 14}, {0, 1, 2, 6, 9, 10, 11, 13, 14}


def pairs(n, x):
    return Counter((i-j) % n for i in x for j in x)


def base(name, n, x, y):
    def response(mark, u, t):
        count = [sum((i+j*u) % n in mark for j in range(t)) for i in range(n)]
        if n == 12:
            return (n-count.count(0)) % 2
        if name == "mirror":
            return sum(v**3 for v in count)
        value = sum(v**2 for v in count)
        return value if name == "square" else value+sum(v > 10 for v in count)

    def expected(j):
        j = min(j, n-j)
        if n == 12:
            return 2 if j in (2, 4) else -1
        if n == 16:
            if j % 2:
                return {1: 1, 3: 1, 5: 3, 7: 5}[j]
            if j % 4 and name == "threshold":
                return 18
        return -1

    limit = 129 if n == 16 else 2*n
    result = []
    for j in range(n):
        w = next((t-1 for t in range(1, limit+1)
                  if response(x, j, t) != response(y, j, t)), -1)
        assert w == expected(j)
        result.append(w)
    if name == "threshold":
        units = sum(w for j, w in enumerate(result) if w > 0 and j % 2)
        other = sum(w for j, w in enumerate(result) if w > 0 and not j % 2)
        assert (units, other) == (20, 72)
        # At s=log_2(36/23), 2^(1−s) = 46/36.
        assert (units+other)*36 == other*46 and 2*23**2 < 36**2 < 4*23**2
    return result


def golden(n, x, y):
    # Directly count all triples touching both ends in each base stride.
    # Evaluate Q, which has its first difference at the same tick as P.
    def triple(a, u, j, w):
        return sum((i+u*j) % n in a and (i+u*w) % n in a for i in a)

    def nonzero(coef, h):
        # Evaluate the coefficient vector by Horner in r^h. Remove the
        # common power r^(w+1) and the common factor six.
        a = b = 0
        for v in coef:
            for _ in range(h):
                a, b = b, a-b
            a += v
        return a or b

    first = []
    fixed = {h: [] for h in range(1, 8)}
    for u in range(n):
        rows = {}
        for w in range(2, n):
            row = [triple(x, u, j, w)-triple(y, u, j, w) for j in range(1, w)]
            if any(row):
                rows[w] = row
        first.append(min(rows, default=-1))
        for h, values in fixed.items():
            values.append(next((w for w in rows if nonzero(rows[w], h)), -1))
    assert first[1] == 7 and fixed[1][1] == -1
    assert all(fixed[h][1] == 7 for h in range(2, 8))
    assert first == fixed[7]
    # r < 5/8 from (5/8)^2+5/8>1. In turn (5/8)^7<1/19.
    assert 5*5+5*8 > 8*8 and 19*5**7 < 8**7
    return first, fixed


def lifts(n, h, u):
    if gcd(n, h, u) != 1:
        return 0
    m = h
    while gcd(m, n) > 1:
        m //= gcd(m, n)
    return (h//m)*sum(gcd(i, m) == 1 for i in range(m))


def scaled(w, h):
    return h*w if w > 0 else -1


def verify(details):
    records = iter(read("coefficients"))
    counts, sums = Counter(), Counter()
    total = 0
    cases = ("original", "before", "after", "square", "threshold", "mirror", "golden")
    for case in cases:
        n, cap, x, y = inputs(case)
        assert len(x) == len(y)
        if n != 16:
            assert pairs(n, x) == pairs(n, y)
        if case == "golden":
            curve, fixed = golden(n, x, y)
            ordinary = fixed[1]
            scales = [*range(1, 10), 12]
            if details:
                for h in fixed:
                    changes = [(u, b, v) for u, (b, v) in enumerate(zip(curve, fixed[h]))
                               if b != v and gcd(n, h, u) == 1]
                    print("h", h, "changed (stride, polynomial, fixed) base delays", changes)
        else:
            ordinary = base(case, n, x, y)
            scales = [*range(1, 13), 15, 16, 17]
        for d in scales:
            slots = n*d
            full = cap*d
            c = delay_sum = c0 = delay0 = cp = delayp = 0
            reached = set()
            restricted = gcd(n, d) == 1
            for h in range(1, d+1):
                if d % h:
                    continue
                for u in range(n):
                    stride = [(d//h)*b for b in range(u, n*h, n) if gcd(b, h) == 1]
                    size = lifts(n, h, u)
                    assert len(stride) == size
                    if restricted:
                        assert size == sum(gcd(h, i) == 1 for i in range(h))
                    reached.update(stride)
                    if not size:
                        continue
                    basic = scaled(ordinary[u], h)
                    actual, exact = basic, ""
                    if case == "after" and h > 1:
                        actual = -1
                    if case == "golden":
                        exact = scaled(curve[u], h)
                        actual = scaled(fixed.get(h, curve)[u], h)
                        if exact > 0:
                            cp += size
                            delayp += exact*size
                    if basic > 0:
                        c0 += size
                        delay0 += size*basic
                    if actual > 0:
                        c += size
                        delay_sum += size*actual
                    key = (case, d, actual, basic, exact)
                    counts[key] += size
                    sums[key] += sum(stride)
            assert reached == set(range(slots))
            if restricted:
                a = sum(w > 0 for w in ordinary)
                b = sum(w for w in ordinary if w > 0)
                period_sum = sum(d//gcd(j, d) for j in range(d))
                assert c0 == a*d and delay0 == b*period_sum
            numerator = delay_sum+full*(slots-c)
            if case == "after":
                assert (c, delay_sum, numerator) == (4, 8, 24*d*d-8*d+8)
            if case == "mirror":
                assert c == delay_sum == 0
            row = next(records)
            reference = [d, slots, full, int(restricted), c, delay_sum, numerator, slots, c0, delay0]
            reference += [cp, delayp] if case == "golden" else ["", ""]
            assert list(row.values()) == [case, *map(str, reference)]
            total += slots
    assert next(records, None) is None
    for row in read("delays"):
        poly = row["curve_delay"]
        key = (row["case"], int(row["d"]), int(row["delay"]),
               int(row["scaled_delay"]), int(poly) if poly else "")
        assert counts.pop(key) == int(row["strides"])
        assert sums.pop(key) == int(row["sum_of_strides"])
    assert not counts and not sums
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O for verification.")
    print("113  Checked", verify("--details" in sys.argv), "strides from base responses")
