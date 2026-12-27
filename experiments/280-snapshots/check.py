"""Check leading terms via single-particle determinant expansions."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as R
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent


def rows(name, header):
    with (HERE/(name+".csv")).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        yield from reader


def determinant(n, i, j):
    # Each path contribution comes from one term of the permutation
    # expansion. In a shortest family, each arc has length ≤ n/2.
    best = n*n+1
    polynomial = Counter()
    for targets in permutations(i):
        delta = [b-a for a, b in zip(j, targets)]
        lengths = [min(abs(v), n-abs(v)) for v in delta]
        total = sum(lengths)
        if total > best:
            continue
        if total < best:
            polynomial.clear()
            best = total
        sign = (-1)**sum(b > a for r, b in enumerate(targets) for a in targets[r+1:])
        paths = factorial(best)//prod(factorial(v) for v in lengths)
        choices = [[w for w in (-1, 0, 1) if abs(v+w*n) == length]
                   for v, length in zip(delta, lengths)]
        for wraps in product(*choices):
            polynomial[sum(wraps)] += sign*paths
    return best, {key: value for key, value in polynomial.items() if value}


def leading(rows_in):
    pairs = 0
    for n in range(3, 9):
        count = ties = bad_guess = high = 0
        low = None
        cancels = set()
        m = n//2
        bound = R(1, 4*(2*n)**(m*m+1))
        for k in range(1, m+1):
            states = {mask: tuple(j for j in range(n) if (mask >> j) & 1)
                      for mask in range(1 << n) if mask.bit_count() == k}
            for col, j in states.items():
                for row, i in states.items():
                    length, terms = determinant(n, i, j)
                    listed = next(rows_in)
                    assert list(map(int, listed[:5])) == [n, k, col, row, length]
                    assert listed[-1] == "1"
                    assert listed[5] == " ".join(f"{w}:{terms[w]}" for w in sorted(terms))
                    flow = [sum(a <= h for a in j)-sum(b <= h for b in i)
                            for h in range(n)]
                    costs = {w: sum(abs(v+w) for v in flow) for w in range(-k, k+1)}
                    assert min(costs.values()) == length <= m*m
                    assert set(terms) == {w for w, v in costs.items() if v == length}
                    assert all(v*(-1 if (k-1)*w % 2 else 1) > 0 for w, v in terms.items())
                    assert max(terms)-min(terms) <= 1-n % 2
                    if len(terms) == 2:
                        ties += 1
                        a, b = terms.values()
                        bad_guess += abs(a) != abs(b)
                    # For even n, consecutive wrap powers at exp(inφ)=i
                    # are perpendicular. Odd n has only one power.
                    square = sum(v*v for v in terms.values())
                    assert square >= 1
                    assert 2*n*bound <= R(1, 4)
                    assert 4*(2*n)**(length+1)*bound < 3
                    high = max(high, length)
                    low = min(low, square) if low is not None else square
                    count += 1
                    if n % 2 == 0:
                        if j == (0, m) and i == (1, n-1):
                            assert sum(terms.values()) == 0
                            cancels.add(1)
                        if j == (0,) and i == (m,):
                            assert sum(v*(-1 if w % 2 else 1) for w, v in terms.items()) == 0
                            cancels.add(-1)
        assert len(cancels) == 2*(1-n % 2)
        pairs += bad_guess
        yield "paths", n, 0, [count, ties, bad_guess, high, low, bound]+[0]*len(cancels)
    assert next(rows_in, None) is None and pairs > 0
    yield "unequal", 8, 0, [pairs]


def gaps():
    for n in range(3, 25):
        r = factorial(2*n-2)//factorial(n-1)**2
        bad = (2*n-3)*r*(r-1)//2
        upper = R(1, 4*(2*n)**((n//2)**2+1))
        assert 8*upper < 1 and bad > 0 and 4*upper < 1
        assert R(1, 4)+R(1, 2*(bad+1)) > upper and 4*R(3, 4) == 3
        yield "menu", n, 0, [r, bad+1, upper]

        def angle(u):
            return R(u, n)

        def sine(u):
            # Fold the absolute argument of sin(πu) into [0,1/2].
            t = u % 2
            direction = -1 if t >= 1 else 1
            return direction*min(t % 1, 1-(t % 1))

        for test, phi in enumerate([R(0), R(1, 4*n), *(R(1, 2)-angle(j) for j in range(n))]):
            c = n*(R(1, 2)-phi)
            one = two = blind = 0
            for h in range(1, n):
                arguments = [angle(2*k+h)+phi for k in range(n)]
                values = list(map(sine, arguments))
                for k, value in enumerate(values):
                    partners = [l for l in range(n) if k != l and values[l] == value]
                    assert partners == [l for l in range(n)
                                        if l != k and (k+l+h-c) % n == 0]
                    if partners:
                        assert len(partners) == 1
                        slope = sine(arguments[k]+R(1, 2))
                        assert slope and slope == -sine(arguments[partners[0]]+R(1, 2))
                        two += int(k < partners[0])
                    else:
                        one += 1
                    # λ is zero iff the two derivative gaps coincide
                    # at the stated short spacing.
                    zero_cos = not sine(angle(2*k)+phi+R(1, 2))
                    assert zero_cos == (values[k] == sine(angle(2*k-h)+phi))
                    blind += zero_cos
            assert one+2*two == n*(n-1)
            power = 0
            if c == int(c):
                v = list(range(1, n+1))
                w = [v[(int(c)-k) % n] for k in range(n)]
                assert sorted(w) == v and v != w
                power = sum(x*y for x, y in zip(v, w))
            else:
                assert two == blind == 0
            yield "gaps", n, test, [4*n*phi, c, one, two, blind, power]


def examples():
    # U at π/6 and π/3 has a diagonal common entry and an
    # off-diagonal common entry. Compute rows in Gaussian units.
    for case, (x, y) in enumerate([(0, 5), (-3, 4)]):
        assert x*x+y*y == 25
        fourier = [125+20*x, 50-10*x, 50-10*x]
        assert all(fourier) and sum(fourier) == 225
        data = [R(1, 3)]*3
        for diag, off in [((2, 1), (-1, 1)), ((1, 0), (-2, 0))]:
            for i in range(3):
                re = im = 0
                for j, (p, q) in enumerate([(5, 0), (5, 0), (x, y)]):
                    v, w = diag if i == j else off
                    re += p*v-q*w
                    im += p*w+q*v
                data.append(R(re*re+im*im, 3*3*3*25))
        assert [27*q for q in data[3:6]] == [1, 1, 25]
        assert 135*data[8] == [85, 109][case]
        # Direct 2x2 determinants with common denominator 9:
        # (2+i)^2 - (−1+i)^2 = 3+6i, and 3(−1+i).
        squares = [R(1+1, 9), R(4+1, 9)]
        assert sorted([R(9+36, 81), R(9+9, 81)]) == squares
        yield "three", 3, case, [*fourier, *data, *squares]

    for q in (4, 64):
        power = 10*q*q+1
        angle = R(6*q*q+1, power)
        assert angle < R(7, 10)
        error = R(8*q, power)
        margin = R(1, 2)-R(1, q)
        assert margin > 0
        yield "noise", 3, q, [1-angle**2, error, 2-R(1, q), margin]


def verify():
    listed = rows("minors", "n k cols rows length powers passed")
    controls = rows("controls", "kind n case values passed")
    count = total = 0
    for group in [leading(listed), gaps(), examples()]:
        for kind, n, case, expected in group:
            key, length, number, values, passed = next(controls)
            assert (key, int(length), int(number), passed) == (kind, n, case, "1")
            assert list(map(R, values.split())) == expected
            if kind == "paths":
                total += expected[0]
            count += 1
    assert next(controls, None) is None
    print("280 independently verified", total, "minors", count, "controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true")
    parser.parse_args()
    verify()
