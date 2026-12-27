"""Check reflected suffixes and integrate by positive binomial coefficients."""
import argparse
import csv
from fractions import Fraction as F
from functools import cache
from itertools import accumulate
from math import comb, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
GRID = 1 << 42
SCALE = 1 << 180


def read(file, header, expected):
    with (BASE/file).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        rows = list(reader)
        assert len(rows) == expected
        return rows


def suffix_starts(m, row=()):
    # At point i, first index strictly farther right than lambda,
    # or m for the empty suffix. Indices start at zero.
    i = len(row)
    if i == m:
        yield row
    else:
        for first in range(max(i+1, row[-1] if row else 0), m+1):
            yield from suffix_starts(m, row+(first,))


def all_patterns(m, r):
    valid = []
    for suffix in suffix_starts(m):
        left = [sum(first <= i for first in suffix) for i in range(m)]
        steps = tuple(4+r*(left[i]-left[i-1])+(4-r)*(suffix[i]-suffix[i-1])
                      for i in range(1, m))
        points = tuple(accumulate(steps, initial=0))
        assert all(x >= 4 for x in steps) and points[-1] <= 8*(m-1)
        close = [points[j]-points[i] for i in range(m) for j in range(i+1, suffix[i])]
        far = [points[j]-points[i] for i in range(m) for j in range(suffix[i], m)]
        if close and far and max(close) >= min(far):
            continue
        # Twice the representative distance (positions in quarters).
        shift = max(close, default=0)+min(far, default=8*m)
        assert all(2*x < shift for x in close) and all(2*x > shift for x in far)
        copies = [(2*x+shift, r) for x in points]+[(2*x-shift, 4-r) for x in points]
        for i, gap in enumerate(steps):
            direct = sum(w for pos, w in copies if 2*points[i] < pos < 2*points[i+1])
            assert gap == 4+direct
        valid.append((steps, close, far))

    # All interval endpoints are integers in quarters. Test boundaries
    # and midpoints through the maximum distance and the infinite tail.
    for t in range(16*(m-1)+2):
        assert any(all(2*v < t for v in near) and all(2*v > t for v in far)
                   for _, near, far in valid)
    assert any(not far for _, _, far in valid)
    return valid


def check_spacings(misses, details):
    data = read("spacings.csv", "m right lambda solutions equal clearance gaps4", 441)
    index = {(int(m), 4*F(right), 4*F(x)): (int(n), int(flat), 4*F(clearance), gaps)
             for m, right, x, n, flat, clearance, gaps in data}
    assert len(index) == len(data)
    for m in range(2, 9):
        for r in (1, 2, 3):
            patterns = all_patterns(m, r)
            if details:
                print("m =", m, "right quarters =", r, "valid patterns =", len(patterns))
            for x in range(0, 8*m+1, 2):
                feasible = {}
                for gaps, near, far in patterns:
                    if any(v >= x for v in near) or any(v <= x for v in far):
                        continue
                    assert gaps not in feasible
                    feasible[gaps] = min(abs(v-x) for v in near+far)
                assert feasible
                n, flat, clearance, text = index[m, r, x]
                assert n == len(feasible)
                assert (n, flat, clearance) == index[m, 4-r, x][:3]
                assert clearance == max(feasible.values())
                first = min(g for g in feasible if feasible[g] == clearance)
                assert text == "+".join(str(v) for v in first)
                if x <= 4:
                    assert n == 1 and first == (8,)*(m-1)
                if x >= 8*(m-1):
                    assert n == 1 and first == (4,)*(m-1)
                equal = sum(max(g) == min(g) for g in feasible)
                middle = (m % 2 == 1 and r == 2 and abs(x-3*m) < 3)
                assert flat == equal == (x < 8)+(x > 4*(m-1))+middle
                if clearance < 2:
                    misses.append(("clearance", m, r, x//2))


@cache
def series(a):
    # Integrate (1−x³)^j on [a,1]. Store positive coefficients.
    h = 1-a
    out = []
    for j in range(513):
        if j:
            h = (3*j*h-a*(1-a**3)**j)/(3*j+1)
        assert h > 0
        scaled = h*comb(2*j, j)*SCALE/4**j
        out.append(scaled//1)
    return out


def pieces(t):
    u = t*t
    unit = 1
    while True:
        a = F(1, 2) if u < F(1, 4) else F(0)
        w = 1/(1+u)
        assert (1-a**3)*w <= F(7, 8)
        p, q = w.numerator, w.denominator
        low = high = 0
        for coeff in reversed(series(a)):
            low = coeff+low*p//q
            high = coeff+1+(high*p+q-1)//q
        # Coefficients were rounded down, so add the tail only above.
        high += (8*7**513*SCALE+8**513-1)//8**513
        factor = isqrt(unit*p*SCALE**2//q)
        assert factor**2*q <= unit*p*SCALE**2 < (factor+1)**2*q
        yield F(factor*low, SCALE**2), F((factor+1)*high, SCALE**2)
        if not a:
            assert unit <= 2**16
            return
        u *= 8
        unit *= 2


@cache
def evaluate(index):
    t = F(index, GRID)
    assert F(1, 2**24) <= t <= 64
    x, X = map(sum, zip(*pieces(t)))
    n = isqrt((GRID**2+index**2)*(SCALE//GRID)**2)
    assert n*n <= (1+t*t)*SCALE**2 < (n+1)**2
    y = (F(n, SCALE)-t*t*X)*2/5
    Y = (F(n+1, SCALE)-t*t*x)*2/5
    assert 0 < x <= X < x+F(1, 10**15)
    assert 0 < y <= Y < y+F(1, 10**15)
    c, C = (4+10*y)/5, (4+10*Y)/5
    low, high = 2*x/C, 2*X/c
    # Use the maximizing expression before reducing to squared speed.
    f = 4*c/5+2*c*(y+t*t*x)-C*C*(1+high*t*t)/2
    g = 4*C/5+2*C*(Y+t*t*X)-c*c*(1+low*t*t)/2
    assert 0 < f <= g < f+F(1, 10**12)
    return low, high, f, g


def bracket(z, i):
    left, right = evaluate(i), evaluate(i+1)
    assert left[0] > z > right[1]
    assert left[2] < right[3]
    return left[2], right[3]


def rounded(text, low, high):
    assert 2*int(text)-1 <= 2000000*low <= 2000000*high < 2*int(text)+1


def check_costs(misses):
    rows = read("costs.csv", "m z F6 compressed6 cost6 ratio6 t_low t_compressed_low", 28)
    multipliers = (2, 3, 4, 8)
    z_values = [F(j, 16) for j in (1, 4, 16, 25, 32, 64, 128)]
    required = {(m, z) for m in multipliers for z in z_values}
    reference = {}
    ratios = {}
    for count, spacing, simple, compressed, total, ratio, n, k in rows:
        m, z = int(count), F(spacing)
        required.remove((m, z))
        a, b = bracket(z, int(n))
        c, d = bracket(m*z, int(k))
        for point, endpoints in ((z, (a, b)), (m*z, (c, d))):
            assert reference.setdefault(point, endpoints) == endpoints
        rounded(simple, a, b)
        rounded(compressed, c, d)
        rounded(total, m*m*c, m*m*d)
        low, high = c*m*m/b, d*m*m/a
        assert m < low <= high < m**2
        rounded(ratio, low, high)
        ratios[m, z] = low, high
        if 16*z == 1 and 5*high >= 6*m:
            assert 5*low >= 6*m
            misses.append(("small z", m))
        if 16*z == 25 and 4*low <= 3*m*m:
            assert 4*high <= 3*m*m
            misses.append(("crossover", m))
        if z == 8 and 100*low <= 99*m*m:
            assert 100*high <= 99*m*m
            misses.append(("large z", m))
    assert not required
    points = sorted(reference)
    assert all(reference[x][0] > reference[y][1] for x, y in zip(points, points[1:]))
    for m in multipliers:
        assert all(ratios[m, a][1] < ratios[m, b][0] for a, b in zip(z_values, z_values[1:]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    misses = []
    check_spacings(misses, parser.parse_args().details)
    check_costs(misses)
    print("343 verified 441 reflected spacing cases and 28 costs. Misses", misses)
