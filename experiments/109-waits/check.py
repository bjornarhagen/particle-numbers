"""Independent gap, modular memory, divisor and rational-sum checks for 109."""
from collections import Counter
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
from math import gcd
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
BASE = HERE.parent/"107-strides"/"controls.csv"


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def rings():
    shared = [0, 6, 12]
    p, q = (shared+list(range(i, 27, 9)) for i in (1, 7))
    for d in (*range(1, 25), 27, 37, 54, 81, 137):
        yield "stretched", d, 27*d, {d*i for i in p}, {d*i for i in q}, 6*d+1
    for d in (2, 3):
        x, y = [{k for k in range(27*d) if k % 27 in s} for s in (p, q)]
        yield "tiled", d, 27*d, x, y, 6*d+1
    yield "matched_gaps", 1, 12, {0, 1, 2, 5, 6, 8}, {0, 1, 4, 6, 7, 8}, 24
    x, y = [{9*i+j for i, v in enumerate((0, 2, 3, 4, 6, 1, 5, 7))
             for j in range(4) if (v | ((v.bit_count()+s) % 2 << 3)) >> j & 1}
            for s in (1, 0)]
    yield "parity", 1, 72, x, y, 144


def odd_gaps(n, m, x, y):
    # Equal mark counts give the same first population. Its successive
    # increments change parity at a gap with odd multiplicity difference.
    parts = gcd(n, m)
    length = n//parts
    gaps = Counter()
    for start in range(parts):
        ax, ay = [], []
        i = start
        for j in range(length):
            if i in x:
                ax.append(j)
            if i in y:
                ay.append(j)
            i = (i+m) % n
        for a in (ax, ay):
            if a:
                gaps[a[0]+length-a[-1]] += 1
                for k in range(1, len(a)):
                    gaps[a[k]-a[k-1]] += 1
    return min((k for k, v in gaps.items() if v % 2), default=-1)


def from_transitions(rule, at_zero, at_one):
    def transition(symbol):
        return tuple((rule >> (2*symbol+s)) & 1 for s in (0, 1))
    maps = [transition(0), transition(1)]
    constants = [k for k in (0, 1) if maps[k][0] == maps[k][1]]
    if len(constants) != 1:
        return -1
    reset = constants[0]
    w = [at_zero, at_one][reset]
    c = maps[reset][0]
    flip = maps[1-reset][0]
    if w < 0 or not (c or flip):
        return -1
    return w+(c == flip)


def mod_four(n, x, y, m, limit):
    # Two bit planes for residues modulo four. Cubes of even residues
    # vanish and cubes of odd residues are unchanged.
    mask = (1 << n)-1
    points = [sum(1 << i for i in z) for z in (x, y)]
    states = [(0, 0), (0, 0)]
    for w in range(limit+1):
        values = []
        for i in range(2):
            low, high = [((v << m) & mask) | (v >> (n-m)) for v in states[i]]
            high ^= low & points[i]
            low ^= points[i]
            states[i] = low, high
            values.append(low.bit_count()+2*(low & high).bit_count())
        if (values[0]-values[1]) % 4:
            assert (values[0]-values[1]) % 4 == 2
            return w
    return -1


def detectors(ref):
    numbers, totals = Counter(), Counter()
    for name, d, n, x, y, cap in rings():
        assert len(x) == len(y)
        all_rules = name in ("matched_gaps", "parity") or (name == "stretched" and d <= 12)
        holes = set(range(n))-x, set(range(n))-y
        seen = delay = 0
        for m in ((1,) if name in ("matched_gaps", "parity") else range(n)):
            marked = odd_gaps(n, m, x, y)
            empty = odd_gaps(n, m, *holes) if all_rules else -1
            if name == "stretched":
                assert empty == -1 and marked <= 6*d
                if d <= 12:
                    assert mod_four(n, x, y, m, 6*d) == marked
                if marked > 0:
                    seen += 1
                    delay += marked
            if name == "matched_gaps":
                assert marked == empty == -1
            if name == "parity":
                assert marked == empty == 3
            for rule in (range(16) if all_rules else (14,)):
                w = from_transitions(rule, empty, marked)
                assert w <= cap
                key = (name, d, n, rule, cap, w)
                numbers[key] += 1
                totals[key] += m
        if name == "stretched":
            assert (seen, delay) == tuple(int(ref[d][k]) for k in ("visible", "delay_sum"))
    count = sum(numbers.values())
    for row in table(HERE/"controls.csv"):
        key = (row["geometry"], *(int(row[k]) for k in "d n rule through delay".split()))
        assert numbers.pop(key) == int(row["strides"])
        assert totals.pop(key) == int(row["sum_of_strides"])
    assert not numbers and not totals
    return count


def coefficients(n, ref):
    # Invert the two coefficient identities of 107. If Y(d) equals
    # [D(d) - 3D(d/3)]/78, then sum_{k|d} k Y(d/k) = sum_{k|d} k².
    y, divisors, D = ([0]*(n+1) for _ in range(3))
    waits, complete, short = [0], [0], [0]
    for d in range(1, n+1):
        q = d
        while not q % 3:
            q //= 3
        c = 27*d-9*q
        f = c-divisors[d]
        assert f > 0 and f % 3 == 0
        y[d] += d*d
        D[d] = 78*y[d] + (0 if d % 3 else 3*D[d//3])
        for k in range(2, n//d+1):
            y[d*k] += d*d-k*y[d]
            divisors[d*k] += f
        numerator = D[d]+54*d*q
        waits.append(numerator)
        complete.append(c)
        short.append(c-f//3)
        assert 0 < numerator <= 162*d*d
        if d in ref:
            assert (numerator, c, c-f//3) == tuple(int(ref[d][key])
                                                  for key in ("wait_num", "visible", "cut"))
    return waits, complete, short


def enclosure(k):
    # Sum the first 32 alternating terms explicitly, then bound the rest
    # through forward differences of its terms starting at 33.
    a = sum(Fraction((-1)**(j-1), j**k) for j in range(1, 33))
    b = [Fraction(1, j**k) for j in range(33, 193)]
    weight = Fraction(1, 2)
    while b:
        assert b[0] > 0
        a += weight*b[0]
        b = [x-y for x, y in zip(b, b[1:])]
        weight /= 2
    g = 1-Fraction(1, 2**(k-1))
    return a/g, (a+2*weight/33**k)/g


def rounded(row, key, low, high=None):
    if high is None:
        high = low
    x = Fraction(row[key])
    delta = Fraction(1, 2*10**12)
    assert x-delta <= low <= high <= x+delta, (row["N"], key)


def means(ref, details):
    probes = sorted({2**j for j in range(18)} | {3**j for j in range(11)} | {137})
    u, c, short = coefficients(probes[-1], ref)
    a, b = enclosure(2), enclosure(3)
    trend = [Fraction(6*b0+13*b1, 48*b0) for b0, b1 in zip(reversed(a), b)]
    reduced = [Fraction(27*z-9, 16*z) for z in a]
    grid = 10**32
    for n, row in zip(probes, table(HERE/"means.csv"), strict=True):
        assert (int(row["N"]), int(row["wait_num"]), int(row["wait_den"])) == (n, u[n], 27*n)
        raw = weighted = full = cut = 0
        for d in range(1, n+1):
            w = (n-d)**2
            raw += (u[d]*grid)//d
            weighted += (u[d]*w*grid)//d
            full += c[d]*w
            cut += short[d]*w
        raw_lo, raw_hi = [Fraction(raw+k, 27*grid) for k in (0, n)]
        s_lo, s_hi = [Fraction(weighted+k, 27*n*n*grid) for k in (0, n)]
        lo, hi = s_lo-n*n*trend[1], s_hi-n*n*trend[0]
        rounded(row, "tapered", s_lo, s_hi)
        rounded(row, "tapered_error", lo, hi)
        rounded(row, "plain_error", raw_lo-6*n*n*trend[1], raw_hi-6*n*n*trend[0])
        full_error = Fraction(full, n*n)-Fraction(27*n*n, 16)
        rounded(row, "count_error", full_error)
        rounded(row, "short_error", Fraction(cut, n*n)-n*n*reduced[1],
                Fraction(cut, n*n)-n*n*reduced[0])
        linear = Fraction((n-1)*(2*n-1), 6*n)
        rounded(row, "bias_error", lo+linear, hi+linear)
        rounded(row, "tiled_error", Fraction(-1, 6)+26*linear/9)
        if n in (3**j for j in range(11)):
            j = next(j for j in range(11) if n == 3**j)
            assert full_error == -Fraction(3*j, 2)-Fraction(27, 16)
        if details and n in (137, 4096, 59049, 131072):
            print(n, "tapered error", row["tapered_error"], "plain error", row["plain_error"])
    return len(probes)


def observer(details):
    for v in range(12):
        assert v**3 % 2 == v % 2 and v**3 % 3 == v % 3
        assert v**3 % 4 == (v % 4 if v % 2 else 0)
    with localcontext() as ctx:
        ctx.prec = 40
        p = Decimal("0.000001")
        for d in (1, 24, 137):
            q = (1+(1-2*p)**(54*d))/2
            exact = q**(6*d+1)
            taps = 6*d+1
            flat = Decimal(6)/(27*d*taps**3)
            half = Decimal(6)/(27*d*Decimal(2)**(10*d)*(2-Decimal(2)**(-6*d))**3)
            assert 0 < half < flat and 0 < exact < 1
            if details:
                print(d, "ideal parity timing under readout noise", f"{exact:.9f}",
                      "minimum gaps", f"{half:.6E}", f"{flat:.6E}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O for verification.")
    details = "--details" in sys.argv
    ref = {int(row["d"]): row for row in table(BASE) if row["geometry"] == "stretched"}
    runs = detectors(ref)
    samples = means(ref, details)
    observer(details)
    print("109  Checked", runs, "rule and stride combinations and", samples, "tapered sums")
