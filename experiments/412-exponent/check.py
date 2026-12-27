"""412. Recompute the bounds and enumerate every counter path independently."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from itertools import product
from pathlib import Path


UNIT = 10**20
SCALE = 2**448
LOG2 = sum(Fraction(1, k*2**k) for k in range(1, 161))


def saved(name, columns, count):
    with Path(__file__).with_name(name+".csv").open(encoding="ascii", newline="") as f:
        header, *rows = csv.reader(f)
    assert header == columns.split() and len(rows) == count
    return rows


def constants():
    low = high = 0
    for x in [Fraction(1, 2), Fraction(1, 3)]:
        for k in range(1, 49, 2):
            low += (-1)**(k//2)*x**k/k
        high += x**49/49
    assert 314159 < 400000*low < 400000*(low+high) < 314160
    assert (Fraction(65, 24))**14 > Fraction(27, 10)**14 > 10**6
    assert Fraction(8, 7) < 2 and 2*14**2 < 195*196


def corner(i):
    if not i:
        return 0, UNIT
    # Even Taylor polynomials on a common grid of step 1/128.
    lo = hi = term_low = term_high = SCALE
    for k in range(2, 195, 2):
        den = 128**2 * (k-1)*k
        term_low = term_low*i*i // den
        term_high = (term_high*i*i+den-1)//den
        if k <= 192:
            lo += term_low
            hi += term_high
        else:
            hi += 2*term_high
    b = UNIT*SCALE//lo
    assert b == UNIT*SCALE//hi
    # Read the binary logarithm one bit at a time.
    assert lo.bit_length() == hi.bit_length()
    n = lo.bit_length()-SCALE.bit_length()
    lo, hi = lo >> n, (hi+(1 << n)-1) >> n
    assert SCALE <= lo <= hi < 2*SCALE
    for _ in range(128):
        lo, hi = lo*lo >> 448, (hi*hi+SCALE-1) >> 448
        n *= 2
        if lo >= 2*SCALE:
            n += 1
            lo, hi = lo//2, (hi+1)//2
        assert SCALE <= lo <= hi < 2*SCALE
    a = (UNIT*n*LOG2)//2**128
    assert a == (UNIT*(n+1)*(LOG2+Fraction(1, 2**160)))//2**128
    return a, b


def weight(i, b):
    if i == 0:
        return 2*b[0]+b[1]
    if i == len(b)-1:
        return b[-2]+2*b[-1]
    return b[i-1]+4*b[i]+b[i+1]


def gap(i, j, k, a):
    if i == j:
        return 0
    slope = a[i]-a[abs(j)]
    run = i-j
    assert max(0, j) <= k <= i
    if k > max(0, j):
        assert (a[k]-a[k-1])*run <= slope
    if k < i:
        assert (a[k+1]-a[k])*run >= slope
    height = ((k-j)*a[i]+(i-k)*a[abs(j)])//run-a[k]
    assert height >= 0
    return height


def integrals(nodes, d):
    # Sweep each row in order of increasing absolute left endpoint.
    l, b = map(list, zip(*nodes[::64//d]))
    a, b = l[::2], b[::2]
    assert len(a) == 14*d+1
    steps = [y-x for x, y in zip(a, a[1:])]
    assert steps == sorted(steps) and steps[0] > 0
    bp = [v+1 for v in b]
    minus = [weight(i, b) for i in range(len(a))]
    plus = [weight(i, bp) for i in range(len(a))]
    fl = fh = uh = rl = rh = 0
    for i, x in enumerate(a):
        right, left = 0, i
        for j in range(i+1):
            y = a[j]
            right = max(j, right)
            while right < i and steps[right]*(i-j) < x-y:
                right += 1
            while left and steps[left-1]*(i+j) > x-y:
                left -= 1
            c = gap(i, j, right, a)+gap(i, -j, left, a)
            f = max(x-l[i-j]+y-l[i+j], 0)
            r = max(x-l[i]+y-l[i], 0)
            low = (1+(i != j))*minus[i]*minus[j]
            high = (1+(i != j))*plus[i]*plus[j]
            fl += f*low
            fh += f*high
            uh += c*high
            rl += r*low
            rh += r*high
    return [Fraction(v, 72*d*d*UNIT**3) for v in (fl, fh, uh, rl, rh)]


def bounds(tests, details):
    rows = saved("bounds", "d F_lo F_hi U_hi R_lo R_hi", 4)
    constants()
    nodes = [corner(i) for i in range(14*128+1)]
    for d, row in zip((8, 16, 32, 64), rows, strict=True):
        values = integrals(nodes, d)
        fields = [int(v) for v in row]
        assert list(map(str, fields)) == row and fields[0] == d
        step = Fraction(1, d*d)
        common = step/4+Fraction(2, UNIT)
        for k, (v, file_value) in enumerate(zip(values, fields[1:], strict=True)):
            if k in (0, 3):
                exact = v*((2-step/2)*100000/314160)**2-common
                assert file_value <= 10**9*exact < file_value+1
            else:
                exact = v*((2+step/2)*100000/314159)**2+common
                exact += Fraction(68, 10**6)+{1: 0, 2: step/8, 4: step}[k]
                assert file_value-1 < 10**9*exact <= file_value
        if details:
            print("412 rate bounds in billionths", *fields)
    _, fl, fh, u, rl, rh = zip(*(map(int, row) for row in rows))
    assert all(max(fl) <= x for x in fh+u)
    assert all(max(rl) <= x for x in rh) and min(rh) >= max(fl)
    assert rl[3] > u[3]
    tests["grid"] = fl[3] > 260000000 and fh[3] < 270000000
    tests["counter"] = rl[3] > 290000000 and rh[3] < 310000000
    tests["early"] = rl[2] > u[2]
    tests["margin"] = rl[3] > u[3]+2000000


def flip(path):
    s = t = record = 0
    moves = []
    other = []
    for w in path:
        if abs(t) < abs(s):
            t += w
            other.append(-w)
            moves.append(2+(w > 0))
        else:
            s += w
            other.append(w)
            moves.append(int(w > 0))
        peak = max(abs(s), abs(t))
        if peak > record:
            assert min(abs(s), abs(t)) >= peak-1 and peak == record+1
            record = peak
    return (s, t), tuple(other), moves


def menu():
    for a, b in [(1, 1), (2, 1), (2, 2), (3, 2), (2, "1/2"), (3, "1/3")]:
        a, b = Fraction(a), Fraction(b)
        factors = [1/(a*b), a*b, b/a, a/b]
        yield (a, b), [(v.numerator, v.denominator) for v in factors]


def enumerate_paths(m, choices):
    count = Counter()
    expected = {}
    for path in product((-1, 1), repeat=m):
        state, image, moves = flip(path)
        s, t = state
        end, original, replay = flip(image)
        assert end == (s, -t) and path == original
        assert all(u == (v if v < 2 else 5-v) for u, v in zip(moves, replay, strict=True))
        if state not in expected:
            expected[state] = [(a*b)**s*(a/b)**t for (a, b), _ in choices]
        for (_, factors), v in zip(choices, expected[state], strict=True):
            n = d = 1
            for idx in moves:
                p, q = factors[idx]
                n *= p
                d *= q
            assert n*v.denominator == d*v.numerator
        count[state] += 1
    assert sum(count.values()) == 1 << m
    return [sum(n*expected[state][k] for state, n in count.items())/(1 << m)
            for k in range(len(choices))]


def cycles(tests, details):
    rows = saved("cycles", "a b m mean scaled fixed_ratio", 48)
    choices = list(menu())
    for m in range(2, 17, 2):
        for k, mean in enumerate(enumerate_paths(m, choices)):
            (a, b), _ = choices[k]
            top = max(a, b, 1/a, 1/b)
            scaled = mean*(2*top/(1+top*top))**m
            # 4 cosh(h) cosh(g) is a sum of four squares or reciprocal squares.
            base = a*a+b*b+1/(a*a)+1/(b*b)
            ratio = mean*(4/base)**(m//2)
            fields = [a, b, m, mean, scaled, ratio]
            assert list(map(str, fields)) == rows[8*k+m//2-1]
            assert mean > 0 and scaled <= (4*m+4)*top
            if k == 0 or m == 2:
                assert ratio == 1
            if k in (2, 4) and m in (4, 16):
                target = 1 if (k, m) == (2, 4) else -1
                tests["ratio", a, b, m] = target*(ratio-1) > 0
            if details:
                print("412 fixed comparison", a, b, m, ratio)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    tests = {}
    details = parser.parse_args().details
    bounds(tests, details)
    cycles(tests, details)
    print("412 verified four rate enclosures and 48 path averages")
    print("Forecast misses", [k for k, ok in tests.items() if not ok])
