"""540. Interval sums and analytic constants for a tuned decaying launch."""
import csv
from fractions import Fraction as Q
from math import factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 10**60
SCALE = 10**12
END = 30


def constants():
    # Largest base ripple. The fourth real component is a difference
    # of nonnegative terms because the third derivative is -.64 times the first.
    a = Q(".24")
    d, g, h = (a*Q(".8")**k for k in (1, 2, 3))
    assert Q(4, 27) < Q(".4")**2
    bounds = ((0, a), (a*a, d), (3*a*d, g+a**3),
              (max(a**4+4*a*g, 3*d*d), h+6*a*a*d*Q(".4")))
    assert all(x*x+y*y <= a*a for x, y in bounds)

    # Real even Fourier modes. High propagators need only |j| >= 4.
    assert (Q(4)*Q(4, 25)-Q(17, 16*4))*4 > 1
    assert 25*(Q(4, 25)-Q(17, 16*16)) > Q(5, 4)**2
    assert Q(17, 16)-Q(16, 25) == Q(13, 20)**2
    M, ball = 40, 3
    E = sum(Q(25**j, factorial(j)) for j in range(48))
    assert 6*ball+2*M**3/E < M
    assert 6*M*M/E < Q(1, 2)
    assert 2*3**10*M*M/E < Q(1, 2)
    assert M*M/E < Q(".01")
    assert Q("1.01")**2 < Q(".098")*sum(Q("2.35")**j/factorial(j) for j in range(18))


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def times(x, y):
    p = [a*b for a in x for b in y]
    return min(p), max(p)


def padded(x, d):
    return x[0]-d, x[1]+d


def display(x):
    low, high = x[0]*SCALE, x[1]*SCALE
    v = floor(low)
    assert v < low <= high < v+1
    return v, v+1


def terms(L):
    w = Q(2*L, 5)
    a = isqrt(floor((Q(17, 16)-w*w)*GRID**2))
    left, right = Q(a, GRID), Q(a+1, GRID)
    assert left >= Q(".65") and right < Q("1.031")
    assert left+Q(1, 2) > w

    def ratio(z):
        return z/(z*z+w*w)

    c = (Q(1), Q(1))
    A = B = (Q(0), Q(0))
    for j in range(END+1):
        if j:
            c = times(c, (-1/(j*left+Q(j*j, 4)), -1/(j*right+Q(j*j, 4))))
        lo, hi = left+Q(j, 2), right+Q(j, 2)
        A = add(A, times(c, (lo-1, hi-1)))
        B = add(B, times(c, (ratio(hi+Q(1, 2)), ratio(lo+Q(1, 2)))))
        yield A, B


def full(A, B, rho):
    return add(A, times(B, (rho, rho)))


def calculate():
    # Each omitted component is bounded by (j+2) 4^j / (j!)².
    j = END+1
    assert Q(8, (j+1)**2) < Q(1, 2)
    tail = 2*Q((j+2)*4**j, factorial(j)**2)
    assert tail < Q(1, 10**40)
    tests, controls = [], []
    for L in (0, 2):
        sums = list(terms(L))
        A, B = (padded(interval, tail) for interval in sums[-1])
        assert A[1] < 0 < B[0]
        root = times(A, (-1/B[0], -1/B[1]))
        assert Q(1, 4) < root[0] <= root[1] < 2
        x = full(A, B, Q(1, 4))
        low, high = (-32, -20) if L else (-12, -7)
        assert low < 100*x[0] <= 100*x[1] < high
        for J in (4, 8, 12, 16):
            part = full(*sums[J], Q(1, 4))
            tests.append((L, J, display(part)[0], *display(x)))
        for a in (0, 1, 2, 4, 8):
            controls.append((L, a, *display(full(A, B, Q(a, 4))), *display(root)))
    return tests, controls


def save(name, fields, rows):
    with (HERE/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)
    print("540", name, len(rows), "rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    constants()
    tests, controls = calculate()
    save("tests.csv", "L J partial low high", tests)
    save("controls.csv", "L rho4 low high root_low root_high", controls)
    print("scaled limits", tests[0][3:], tests[4][3:])
