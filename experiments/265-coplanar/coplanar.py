"""Test the three geometric constructions for coplanar measurements."""
import csv
from fractions import Fraction as F
from itertools import combinations, permutations
from math import gcd, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
GRID = [F(k, 2) for k in (-4, -2, -1, 0, 1, 2, 4)]


def write(name, cols, rows):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        dest = csv.writer(f, lineterminator="\n")
        dest.writerow(cols.split())
        for row in rows:
            assert len(row) == len(cols.split())
            dest.writerow(row)


def mv(a, x):
    return [sum(v*t for v, t in zip(row, x, strict=True)) for row in a]


def bilinear(x, a, y):
    return sum(v*t for v, t in zip(x, mv(a, y), strict=True))


def cross(x, y):
    return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]


def square(data):
    return sum(v*v for v in data)


def det(matrix):
    total = 0
    for perm in permutations(range(len(matrix))):
        sign = (-1)**sum(x > y for x, y in combinations(perm, 2))
        total += sign*prod(row[k] for row, k in zip(matrix, perm))
    return total


def whole(s, c=None):
    assert s[0][0]+s[1][1] == s[2][2]
    if c is None:
        c = [[0, 0]]*3
    x, y, r = s[2]
    t = [[-2*(r+x), -2*y], [-2*y, -2*(r-x)]]
    return [list(row)+list(z) for row, z in zip(s, c)]+[
        list(row)+z for row, z in zip(zip(*c), t)]


def contrasts(L, n):
    # Zero-frequency weight, and sum and difference within each signed pair.
    # All normalizations are common to the two states on this axis.
    x, y = n
    u, v, w = x*x-y*y, 2*x*y, x*x+y*y
    a = [u, v, w, 0, 0]
    results = [bilinear(a, L, a)]
    for first, second in [([-v, u, 0, 0, 0], [0, 0, 0, x, y]),
                          ([-u, -v, 3*w, 0, 0], [0, 0, 0, -2*y, 2*x])]:
        results.append(bilinear(first, L, first)+w*bilinear(second, L, second))
        results.append(bilinear(first, L, second))
    return results


def paired(a, b):
    return [[x*v+y*u for u, v in zip(a, b)] for x, y in zip(a, b)]


def in_plane(axes, record):
    i, j, k = axes
    s, v, p = sum(axes), i*j+j*k+k*i, i*j*k
    choices = []
    for k in axes:
        i, j = (x for x in axes if x != k)
        d, n = 2*k-i-j, k*(i+j)-2*i*j
        r = i*j*d-k*n
        assert r == -s*k*k+(s*s-v)*k+6*p-s*v
        if r:
            choices.append((k, i, j, d, n, r))
        else:
            record("excluded", [*axes, k], True)
    k, i, j, d, n, r = choices[0]
    a, b = [1-i*j, -i-j, 1+i*j], [d-k*n, -k*d-n, d+k*n]
    S = paired(a, b)
    L = whole(S)
    assert all(not any(contrasts(L, (t, 1))) for t in axes)
    assert det(S) == 0 and det([row[3:] for row in L[3:]]) < 0
    assert mv(L, cross(a, b)+[0, 0]) == [0]*5 and any(cross(a, b))
    f, q, e = (bilinear(x, S, y)/4 for x, y in [
        ((-1, 0, -1), (-1, 0, -1)), ((-1, 0, -1), (-1, 0, 3)),
        ((-1, 0, 3), (-1, 0, 3))])
    h = L[-1][-1]
    assert h == f-e and f*e-q*q == -4*r*r < 0
    for idx in range(5):
        b = F(idx, 8)
        tau = 1-b*b
        norm = f-2*q*b+e*b*b
        if norm and norm != h*tau:
            break
    else:
        raise ArithmeticError("both quadratic exclusions exhausted all five choices")
    result = [k, r, f, q, e, h, idx]
    for m in range(21):
        z = 4**m
        other = z-h
        if other <= 0:
            continue
        offset = h/(z*other)
        U = [[f+b*b*offset, q+b*offset], [q+b*offset, e+offset]]
        assert bilinear((1, -b), U, (1, -b)) == norm
        alpha = (z*tau+other*tau+norm)/2
        beta = alpha-norm
        if det(U) < 0 and min(alpha, beta) > 0:
            first, second = tau-alpha/z, tau-beta/other
            assert first*second < 0
            return [*result, m, det(U), alpha, beta, first, second]
    return result+[""]*6


def quartic(a4, a3, a2, a1, a0):
    y = a2/6
    r = (a4+a0)/4+y/2
    u, v = (a4-a0)/4, (a3+a1)/8
    w = (a3-a1)/8
    return [[r-y, w, u], [w, y, v], [u, v, r]]


def vertical(axes):
    i, j, k = axes
    s, v, p = sum(axes), i*j+j*k+k*i, i*j*k
    a, b = (p+s)/2, -(v+1)/2
    c = [[a, b], [1, p], [-(a+p)/3, (b-1)/3]]
    u, w = zip(*c)
    z = cross(u, w)
    gram = square(z)
    trace = square(u)+square(w)
    cubic = [F(1), -s, v, -p]
    first = quartic(*cubic, F(0))
    second = quartic(F(0), *cubic)
    area = square(cross(mv(first, z), mv(second, z)))
    zero = [[F(0)]*3]*3
    for matrix in [whole(first), whole(second), whole(zero, c)]:
        assert all(not any(contrasts(matrix, (t, 1))) for t in axes)
    scale = sum(square(row) for field in (first, second) for row in whole(field))
    for j in range(21):
        gap = 4**j*gram-trace*scale
        if gap > 0:
            mixed = [[2**j*y for y in row] for row in c]
            start = det(whole(first, mixed))
            opposite = [[-x for x in row] for row in first]
            assert start == -det(whole(opposite, mixed))
            return [area, j, gap, start]
    return [area, "", "", ""]


class Radical:
    """Sum of rational multiples of distinct square-free roots."""
    def __init__(self, data):
        self.data = {k: F(v) for k, v in data.items() if v}

    def __neg__(self):
        return Radical({k: -v for k, v in self.data.items()})

    def __add__(self, other):
        out = self.data.copy()
        for k, v in radical(other).data.items():
            out[k] = out.get(k, 0)+v
        return Radical(out)

    __radd__ = __add__

    def __sub__(self, other):
        return self+-other

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        out = {}
        for i, a in self.data.items():
            for j, b in radical(other).data.items():
                d = gcd(i, j)
                key = i*j//(d*d)
                out[key] = out.get(key, 0)+d*a*b
        return Radical(out)

    __rmul__ = __mul__

    def __bool__(self):
        return bool(self.data)


def radical(x):
    return x if isinstance(x, Radical) else Radical({1: x})


def rational(x):
    data = radical(x).data
    assert not set(data)-{1}
    return data.get(1, F(0))


def winding(state):
    def bracket(i, j):
        return state[i][0]*state[j][1]-state[i][1]*state[j][0]
    a, b, c = bracket(0, 1), bracket(2, 0), bracket(2, 1)
    return rational(a*a-b*b-c*c)


def examples(record):
    r, s, t = [Radical({k: 1}) for k in (2, 3, 5)]
    for special in (False, True):
        if special:
            x = [(0, 0), (0, t), (-F(2, 5)*t, 0), (0, r*t), (F(14, 15)*r*t, F(5, 3))]
            y = [(t, 0), (0, 1), (F(3, 5)*t, 0), (0, r), (-F(2, 5)*r*t, F(5, 3)*t)]
            S = [[-5, 0, -3], [0, 4, 0], [-3, 0, -1]]
            C = [[0, 2*r], [4*r, 0], [0, -F(2, 3)*r]]
            axes = [(r, 1), (r, -1), (0, 1)]
            control = paired((1, 0, -F(1, 3)), (0, 1, 0))
            z = cross(*zip(*C))
            assert any(z) and not any(mv(control, z))
            assert all(not any(contrasts(whole(control, C), n)) for n in axes)
            record("radical", [rational(v) for v in mv(control, z)], True)
        else:
            x = [(-F(5, 4), 0), (0, 1), (1, 0), (-2, r), (0, 1)]
            y = [(-F(3, 4), 0), (0, r), (1, 0), (-2, 1), (0, r)]
            S = [[1, 0, -F(1, 2)], [0, -1, 0], [-F(1, 2), 0, 0]]
            C = [[1, 0], [0, -1], [0, 0]]
            axes = [(1, 0), (1, s), (1, -s)]
        L = whole(S, C)
        def entry(state, i, j):
            return sum(v*w for v, w in zip(state[i], state[j]))
        for i in range(5):
            for j in range(5):
                assert not (entry(x, i, j)-entry(y, i, j)-L[i][j])
        assert all(not any(contrasts(L, n)) for n in axes)
        a, b = winding(x), winding(y)
        record("exception" if special else "equilateral", [a, b], a*b < 0)


def tilted(record):
    for a, b, c in [(1, 2, 3), (2, 3, 1), (1, 3, 2), (3, -1, 2), (0, 1, 2), (3, 4, 5)]:
        h = [1-F((a+sign*b)**2, c*c) for sign in (-1, 1)]
        endpoints = sorted(set(h+[-x for x in h]))
        trials = {F(2)**m for m in range(-3, 5)} | set(endpoints)
        trials.update((x+y)/2 for x, y in zip(endpoints, endpoints[1:]))
        hits = 0
        for t in trials:
            # Reflection of XY terms and conjugation exchange the states.
            plus = [(1, 0), (1, 0), (-2, 0), (0, t), (0, -t), (-2*t, 0)]
            reflected = [(x*k, -y*k) for (x, y), k in zip(plus, [1, 1, 1, 1, 1, -1])]
            assert reflected == plus[:3]+[(0, -t), (0, t), (2*t, 0)]
            values = [(h[0]+t)*(h[1]-t), (h[0]-t)*(h[1]+t)]
            hits += bool(t and prod(values) < 0)
        expected = a != 0 and a*a+b*b != c*c
        record("tilted", [a, b, c, len(trials), hits], bool(hits) == expected)


def run():
    cases, controls = [], []
    def record(name, values, good):
        controls.append((name, " ".join(map(str, values)), int(good)))
    for axes in combinations(GRID, 3):
        first = in_plane(axes, record)
        second = vertical(axes)
        ok = first[-1] != "" and second[0] > 0 and second[1] != ""
        cases.append((*axes, *first, *second, int(ok)))
    count = len(controls)
    record("omissions", [count], count > 0)
    examples(record)
    tilted(record)
    write("cases", "i j k choice R f d e h bindex m detUprime alpha2 beta2 "
          "winding1 winding2 independent scale_power gap determinant passed", cases)
    write("controls", "name values passed", controls)
    print("265 triples", len(cases), "controls", len(controls),
          "misses", [row[:3] for row in cases+controls if not row[-1]], flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
