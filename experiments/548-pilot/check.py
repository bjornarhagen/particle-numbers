"""548. Independent checker for the finite paths and all-scale feasibility."""

import argparse
import csv
from fractions import Fraction as Q
from math import factorial, isqrt, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = 99495000


def margins():
    R = Q(5, 2)
    lo, hi = Q("3.1415"), Q("3.1416")
    # pi/4=atan(1/2)+atan(1/3).
    def estimate(terms):
        return 4*sum(Q((-1)**j, (2*j+1)*d**(2*j+1))
                     for j in range(terms) for d in (2, 3))
    assert lo < estimate(16) < estimate(15) < hi
    assert Q(1, 70)-Q(1, 180)-Q(3, BASE) > Q(1, 120)
    assert Q(1, 70) < Q(1, 68)
    assert hi*R*(Q(1, 68)+Q(3, BASE)) < Q(".12")
    assert 3*hi/68 < Q(".14")*(1-(hi/68)**2/2)
    h = Q(".14")/R
    assert h+7*h*h+6*h**3+h**4 < Q(1, 4)
    slack = Q(2, 10**6)
    assert 181 < BASE*slack
    assert (BASE-180)/3 > 10**7
    assert Q(1, 4)*120+Q(1, 2) < 31
    # First synthetic gap selects either protocol's intended label for all g.
    assert 6308**2*R < BASE-180 < BASE < 6309**2*R
    assert 3642**2*3*R < BASE < 3643**2*3*R
    assert 2010 < 3642 and 3643 < 4110-10
    assert 6030 < 6308 and 6309 < 3*4110-10
    # Center times, including a preceding center and the last low gate.
    assert lo*R/2-Q(".12") > Q("3.8")
    end = hi*R/2 + hi*R*1989900/(BASE-181) + 6*R/(BASE-180)
    assert end < Q("4.5")
    assert hi*R*(Q(1, 2)-Q(1, 70)+Q(10, 300*9974*(1-slack))) < Q("3.84")
    assert sum(Q("1.9")**j/factorial(j) for j in range(12)) > Q(1, 2)/Q(".075")
    assert sum(Q("1.92")**j/factorial(j) for j in range(20))+2*Q(2**20, factorial(20)) < Q(1, 2)/Q(".07")
    # Common pilot error, measured in high or low sensor units.
    assert Q(".075")*hi*R*361*(1+slack)**2/(1-slack)**2 < 214
    assert 2*R**2/(1-slack) < 13 and 3*4*R**4 < 22**2*(1-slack)
    assert 9974**2 <= BASE
    assert Q(214, 300)+Q(214*3+13, 9974) < 1
    assert Q(3*214, 300*5)+Q(22, 9974) < 1
    assert Q(10, 300*9974) < Q(663300, BASE)


def logical_edges():
    # Assign a winner to each of the four histories along the four edges.
    possible = set()
    for word in range(16):
        first = word & 1
        second = (word >> 1) & 1
        third = (word >> 2) & 1
        fourth = word >> 3
        high = {first, 2+second}
        low = {2*third, 1+2*fourth}
        if high.isdisjoint(low):
            possible.add(tuple(int(j in high) for j in range(4)))
    assert possible == {(1, 0, 0, 1), (0, 1, 1, 0)}
    return possible


def locations(N, axis, length, full):
    # Reverse the path, walking in units of a common reduced denominator.
    grid = lcm(70, N-180, N//3)
    high, low = grid//(N-180), grid//(N//3)
    step = low if axis else high
    assert length*step*180 == grid
    indices = range(length-1, -1, -1) if full else (length-1, length-2, length//2, 1, 0)
    first, last, worst, count = 2*N, 0, 0, 0
    for i in indices:
        w = grid//70-i*step
        for a in (w-low-high, w-low, w-high, w):
            assert 68*a <= grid <= 120*a
            # Work in residuals relative to the fixed count N. The nearest
            # multiple of 3*grid defines r. The nearest 6*a shift defines n.
            rem = (N*a) % (3*grid)
            if 2*rem >= 3*grid:
                rem -= 3*grid
            delta = (3*a-rem)//(6*a)
            n = N+6*delta
            residual = rem+(n-N)*a
            assert -3*a < residual <= 3*a and abs(delta) <= 30
            if n < first:
                first = n
            if n > last:
                last = n
            if abs(residual) > worst:
                worst = abs(residual)
            count += 1
    return count, first, last, -(-10**9*worst//grid)


def rows():
    choices = logical_edges()
    for g in [0, 1, 2, 5, 10]:
        scale = 3**g
        paths = [552750*scale**2-1, 184250*scale**2]
        N = (paths[0]+1)*180
        L = isqrt(N//90000)
        assert N == BASE*scale**2 and 33 <= L < 663300*scale
        assert Q(paths[0], N-180) == Q(3*paths[1], N)
        # The same two path lengths for M=N have the same parity after
        # extending the high path by one edge.
        assert (paths[0]+1-paths[1]) % 2 == 0
        paths_by_start = [[], []]
        for axis, length in enumerate(paths):
            counts = locations(N, axis, length, g == 0)
            for initial in (0, 1):
                bit = initial
                transitions = {t[0]: t[1+axis] for t in choices}
                for _ in range(length if g == 0 else length % 2):
                    bit = transitions[bit]
                paths_by_start[initial].append(bit)
            yield (g, N, L, axis, length, *counts, 0, paths_by_start[0][-1])
        assert all(set(results) == {0, 1} for results in paths_by_start)


def controls():
    for g in [0, 1, 2, 5, 10]:
        N = BASE*3**(2*g)
        L = isqrt(N//90000)
        n = min(range(N-105, N+106), key=lambda u: (u % 210, abs(u-N), -u))
        assert n % 210 == 0 and -105 < n-N <= 105
        a = isqrt(n)
        M = N-180
        for length in (L, L*10):
            v = (n-M)*length
            lower = 1099*v*a*500//M
            upper = -(-(189*(a+1)*a*v+4000*M)*3125//(a*M))
            assert lower < upper
            assert (upper < 10**6 if length == L else lower > 10**6)
            yield (g, N, n, L, length, lower, upper)


def verify(name, header, generated, verbose):
    with (HERE/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        data = [tuple(map(int, line)) for line in reader]
    check = list(generated)
    assert len(check) == len(data) == 10
    for row, expected in zip(data, check):
        assert row == expected, (row, expected)
        if verbose:
            print(name, *row)
    print("548 verified", name, len(check), "rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    fields = "g N L axis steps points min_n max_n max_phase start end"
    verify("tests.csv", fields, rows(), args.details)
    verify("controls.csv", "g N n L l lower upper", controls(), args.details)
