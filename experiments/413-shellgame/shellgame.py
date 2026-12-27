"""413. Follow the low digits, then optimize exact decisions on fifteen settings."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
ZERO = (0,)*8
BITS = 128
UNIT = 1 << BITS
EMPTY = (7, 15, 23, 28, 31)


def layer(n):
    i = 0
    while n % 4 == 0:
        i += 1
        n //= 4
    return i if n % 8 == 7 else -1


def low_bits(n, m, questions):
    r = d = 0
    while True:
        questions.add((d, r))
        odd = (n >> d) & 1
        r += odd << d
        d += 1
        if not odd and m-d < 4:
            return False, d
        questions.add((d, r))
        second = (n >> d) & 1
        r += second << d
        d += 1
        if odd and second:
            questions.add((d, r))
            return bool((n >> d) & 1), d+1
        if odd or second:
            return False, d


def missed(d, k):
    a = min(k, max((d-1)//2, 0))
    return (F(1, 4**a)-F(1, 4**k))/6


def safe(a, b, l):
    gap = a-b
    v = (gap & -gap).bit_length()-1
    return v % 2 == 1 or (2*l-v >= 3 and (gap >> v) % 8 in (3, 5))


def shifts():
    sizes = [1, 2]
    for l in range(2, 19):
        sizes.append(max(2*sizes[-1], 6*sizes[-2]))
    for l in (1, 2):
        def extend(prefix):
            best = len(prefix)
            for x in range(prefix[-1]+1 if prefix else 0, 4**l):
                if all(safe(x, y, l) for y in prefix):
                    best = max(best, extend(prefix+[x]))
            return best

        assert extend([]) == sizes[l]
    values = [0]
    for k in (1, 2, 3):
        values = [16*a+b for a in values for b in (0, 3, 6, 8, 11, 14)]
        assert len(set(values)) == sizes[2*k] == 6**k
        for x, y in product(values, repeat=2):
            assert (layer(7*16**k+x-y) >= 0) == (x == y)
    return sizes


def costs():
    sizes = shifts()
    for m in range(3, 19):
        k = (m-1)//2
        questions = set()
        nmax = 1 << m
        labels = [layer(n) for n in range(1, nmax+1)]
        lengths = [0]*(m+1)
        total = peak = 0
        for n, label in enumerate(labels, 1):
            result, length = low_bits(n, m, questions)
            assert result == (label >= 0)
            if result:
                assert length == 2*label+3
                lengths[length] += 1
            peak = max(peak, length)
            total += length
        for d in range(m+1):
            assert F(sum(lengths[d+1:]), nmax) == missed(d, k)
        assert len(questions) == 4*k-1 and peak == 2*k+1
        assert F(total, nmax) == 3-F(5, 4**k)
        assert sizes[m] == 6**(m//2)*2**(m % 2)
        yield m, sum(lengths), len(questions), peak, F(total, nmax), sizes[m]


def basis():
    intervals = {8: (0, 0)}
    for i in (4, 2, 6, 1, 3, 5, 7):
        k = min(2*i, 16-2*i)
        a, b = intervals[k]
        if 2*i > 8:
            a, b = -b, -a
        low = isqrt((2*UNIT+a)*UNIT)
        high = 1+isqrt((2*UNIT+b)*UNIT)
        intervals[i] = low, high
    return [(UNIT, UNIT)]+[intervals[i] for i in range(1, 8)]


ROOTS = basis()


def less(x, y):
    if x == y:
        return False
    lo = hi = 0
    for a, b, (l, r) in zip(x, y, ROOTS, strict=True):
        c = a-b
        lo += c*(l if c > 0 else r)
        hi += c*(r if c > 0 else l)
    assert hi < 0 or lo > 0, (x, y)
    return hi < 0


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def scalar(c):
    return (c,)+(0,)*7


def setup():
    assert EMPTY == tuple(n for n in range(1, 33) if layer(n) >= 0)
    settings = []
    for j, count in enumerate((1, 2, 4, 2, 6), 1):
        scales = [1, 3] if j in (3, 5) else [1]
        offsets = {(x, x*e % 16) for c in scales for x in [c << (5-j)] for e in EMPTY}
        assert len(offsets) == count
        settings.extend(sorted(offsets))
    # Minus is the plus law shifted by half a turn.
    return [[(n*x-t+half) % 32 for n in range(1, 33)]
            for x, t in settings for half in (0, 16)]


PHASES = setup()
ASK = range(0, 30, 2)
TARGET = sum(1 << (n-1) for n in EMPTY)
ALL = (1 << 32)-1
ALLOWED = [sum(1 << j for j, r in enumerate(row) if r != 16) for row in PHASES]


def multiply(poly, r, b):
    out = [b*c for c in poly]
    for j, c in enumerate(poly):
        if c:
            k = j+r
            out[k % 16] += -c if k & 16 else c
            k = j-r
            out[k % 16] += -c if k & 16 else c
    return out


def sums(b):
    data = {}

    def visit(history, polynomials):
        groups = [[0]*16 for _ in range(2)]
        for n, poly in enumerate(polynomials, 1):
            values = groups[n in EMPTY]
            for i, c in enumerate(poly):
                values[i] += c
        for v in groups:
            assert v[8] == 0 and all(v[j] == -v[16-j] for j in range(1, 8))
        data[history] = tuple(tuple(v[:8]) for v in groups)
        if len(history) < 4:
            for s in range(history[-1] if history else 0, 30):
                nxt = [multiply(p, r, b) for p, r in zip(polynomials, PHASES[s])]
                visit(history+(s,), nxt)

    visit((), [[1]+[0]*15]*32)
    assert len(data) == 46376 and data[()] == (scalar(27), scalar(5))
    return data


def after(history, answer):
    return tuple(sorted(history+(answer,)))


def can_finish(history):
    # Is a single setting enough to remove all mixed answer branches?
    mask = ALL
    for s in history:
        mask &= ALLOWED[s]
    for i in ASK:
        if all(not (mask & TARGET & ALLOWED[j] and mask & ~TARGET & ALLOWED[j])
               for j in (i, i+1)):
            return True
    return False


def mean_cost(data):
    @lru_cache(None)
    def cost(history):
        a, b = data[history]
        if ZERO in (a, b):
            return ZERO
        # Use a common denominator 4**4 throughout, before dividing by 32.
        charge = tuple(v*4**(4-len(history)) for v in plus(a, b))
        if len(history) == 4:
            return charge if can_finish(history) else None
        best = None
        for i in ASK:
            left = cost(after(history, i))
            right = cost(after(history, i+1))
            if left is None or right is None:
                continue
            value = plus(left, right)
            if best is None or less(value, best):
                best = value
        return None if best is None else plus(charge, best)

    result = cost(())
    assert result is not None
    cost.cache_clear()
    return tuple(F(v, 32*4**4) for v in result)


def optimum(data, b, d):
    @lru_cache(None)
    def risk(history):
        if len(history) == d:
            x, y = data[history]
            return x if less(x, y) else y
        best = None
        for i in ASK:
            value = plus(risk(after(history, i)), risk(after(history, i+1)))
            if best is None or less(value, best):
                best = value
        return best

    fixed = None
    count = 0
    for settings in combinations_with_replacement(ASK, d):
        count += 1
        value = ZERO
        for signs in product((0, 1), repeat=d):
            path = tuple(sorted(j+s for j, s in zip(settings, signs)))
            value = plus(value, risk(path))
        if fixed is None or less(value, fixed):
            fixed = value
    adaptive = risk(())
    risk.cache_clear()
    if d == 4:
        assert count == 3060
    return [tuple(F(v, 32*(2*b)**d) for v in arr) for arr in (fixed, adaptive)]


def errors(tests):
    menu = scalar(F(5, 32))
    cap = scalar(F(43, 16))
    for b in (2, 4):
        data = sums(b)
        if b == 2:
            mean = mean_cost(data)
            assert not less(cap, mean)
            tests["mean"] = mean == cap
            # Both readings referenced at seven, including their original signs.
            witness = tuple(sorted(PHASES.index([((n-7)*x) % 32 for n in range(1, 33)])
                                   for x in (8, 12)))
            full, empty = data[witness]
            assert plus(full, empty) == scalar(128) and less(full, empty)
        previous = menu, menu
        for d in range(5):
            fixed, adaptive = optimum(data, b, d)
            ref = missed(d, 2)
            assert not less(fixed, adaptive) and not less(adaptive, ZERO)
            assert not less(previous[0], fixed) and not less(previous[1], adaptive)
            if b == 2:
                assert not less(scalar(ref), adaptive)
                if d == 2:
                    tests["two"] = less(fixed, scalar(ref))
                elif d >= 3:
                    tests["adaptive", d] = adaptive == scalar(ref)
            elif d < 4:
                tests["half", d] = fixed == adaptive == menu
            else:
                tests["half", d] = less(fixed, menu)
            yield (F(2, b), d, ref, *fixed, *adaptive, *mean)
            previous = fixed, adaptive
        del data


def write(name, fields, rows, length):
    assert len(rows) == length
    with (HERE/(name+".csv")).open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)
    print("413", name, length)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests = {}
    fields = ["v", "d", "bit_error"]
    fields.extend(label+str(i) for label in ("fixed", "adaptive", "mean") for i in range(8))
    table = list(costs())
    scores = list(errors(tests))
    write("costs", "m empty fixed adaptive average shifts".split(), table, 16)
    write("errors", fields, scores, 10)
    print("Forecast misses", [key for key, ok in tests.items() if not ok])
