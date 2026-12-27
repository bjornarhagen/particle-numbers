"""536. Recheck analytic last failures with fractions and replay 533 Gauss trajectories."""
import argparse
import csv
import sys
from fractions import Fraction as Q
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from math import factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load_solver():
    source = HERE.parent/"533-swings"/"check.py"
    if not source.is_file():
        source = HERE/"replay533.py"
    spec = spec_from_file_location("swings533", source)
    assert spec is not None and spec.loader is not None
    solver = module_from_spec(spec)
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(solver)
    finally:
        sys.dont_write_bytecode = previous
    return solver


wave = load_solver()

GRID = 1 << 255
PAD = Q(1, 10**42)


def root(x):
    return Q(isqrt(floor(x*GRID**2)), GRID)


def expminus(x):
    assert 0 < x < 3
    val = term = GRID
    a = floor(x*GRID)
    for j in range(1, 101):
        term = term*a//(GRID*j)
        val += term
    return Q(GRID, val)


PI = Q(floor(4*GRID*sum(Q((-1)**j, (2*j+1)*d**(2*j+1))
                        for d in (2, 3) for j in range(145))), GRID)
C = PI*5/4
F = expminus(C/2)
TEN = Q(1, 10)


def margins():
    assert factorial(101) > 2*3**101*GRID
    assert Q("3.926") < C < Q("3.927") and Q(".14") < F < Q(".141")
    n = 60000
    u = Q(1, 20000)
    assert 400*u**-2 < 64*n*n-425
    M = Q("1.001")
    assert M**2 > 1+Q(3, 2)*u*u and M**4 < Q(3, 2)
    assert 2*M**3+1 < Q("3.01")
    assert 4*M**3*Q("3.01")+Q(3, 2)*u*M**4 < Q("12.1")
    assert 2*Q("12.1")+Q(1, 4)+Q(1, 32) < 25
    assert 2+26*u < Q("2.1") and Q("1.05") < Q("1.1")*(1-Q("1.05")*u*u)
    assert 13+2*u < 14 and Q(25, 4)+3*u < 7 and 8+14+2*u < 30
    assert 0 < Q(9, 4)-Q(11, 16)-30*u < Q(9, 4)+30*u < 4
    assert Q(425, 64)/(1-Q(425, 64*n*n)) < 8
    assert 25*(1+Q(4, n*n))**2 < 26 and 4*C < 26
    e = Q(1, n*244)
    assert 244**2 < n and 26 < 244
    assert expminus(C*Q(".586"))-TEN > e+Q(26, n*n)
    assert TEN-expminus(C*Q(".587")) > e+Q(26, n*n)
    assert expminus(C*Q(".588")) > Q(".099")
    assert Q(".099")*C > 2*(Q(26, n)+n*e)
    assert Q(".04")+2*e < TEN and Q(".15")**2+e < Q(".04")
    for N, twice in ((60000, 4), (67000, 3), (100000, 2)):
        z = C*twice/2
        low = z-z*z/(2*N)-Q(26, N)-1/(Q(".14")*isqrt(N))
        assert (Q(".086")*N-4)**2*low > 900*PI*N


@lru_cache(maxsize=256)
def enclosure(n, i):
    q = root(Q(400, 64*n*n-425))
    E = expminus(PI*i*q/2)
    a = (36-11*E)/16
    return (E*(1+(a-30*q)*q*q)-PAD, E*(1+(a+30*q)*q*q)+PAD)


def noise(n, i, mode, pos):
    direction = mode*(-1)**i if mode else (1 if pos else -1)
    return root(Q(1, n**3))*direction


def early(n, mode):
    h = n//2
    if n % 2:
        return h+1
    return h+int(mode*(-1)**h > 0)


def interval(n, mode, j):
    # Compare squared waits with integers.
    y = noise(n, j, mode, True)
    lo, hi = enclosure(n, j)
    assert F > hi+y+PAD
    return (900*PI*F/(F-lo-y), 900*PI*F/(F-hi-y))


def gate(n, mode, i):
    a, b = enclosure(n, i)
    e = noise(n, i, mode, False)
    if a+e > TEN+PAD:
        return True
    assert b+e < TEN-PAD, ("open visibility", n, i)
    return False


def verify_swing(n, mode, s, v, ell, j, m):
    assert ell == early(n, mode) and j == ell+2+s
    assert enclosure(n, ell-1)[0]+noise(n, ell-1, mode, False) > F+PAD
    assert enclosure(n, ell)[1]+noise(n, ell, mode, False) < F-PAD
    lo, hi = interval(n, mode, j)
    assert m*m+PAD < lo and hi+PAD < (m+1)**2
    assert gate(n, mode, v) and not gate(n, mode, v+1)


def read(name, fields):
    with (HERE/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        return [tuple(map(int, row)) for row in reader]


def check_last(details):
    rows = read("controls.csv", "parity mode cap last first j m missing")
    assert len(rows) == 6
    counts = set()
    for index, row in enumerate(rows):
        parity, mode, cap, n, ell, j, m, missing = row
        assert (parity, mode+1) == divmod(index, 3)
        assert cap == (67000 if parity else 100000)
        assert 60000 <= n < cap and n % 2 == parity and missing > 0
        verify_swing(n, mode, -1, j+m-missing, ell, j, m)
        if mode:
            counts.update((n, n+4))
        for N in range(n+2, cap, 2):
            J = early(N, mode)+1
            if 2*J-N >= 4:
                continue  # The uniform bound in margins() applies.
            lo, hi = interval(N, mode, J)
            high_wait = isqrt(floor(hi+PAD))
            assert gate(N, mode, J+high_wait), (N, mode, "possible later failure")
        if details:
            print("controls.csv", *row)
    return sorted(counts)


def trajectories(counts, details):
    expected = read("tests.csv", wave.HEADER)
    assert len(expected) == 6*len(counts)
    for index, n in enumerate(counts):
        low = wave.integrate(n, 8)
        high = wave.integrate(n, 16)
        delta = n**1.5*max(abs(a-b) for a, b in zip(low, high, strict=True))
        assert delta < .01
        print(n, "maximum brightness change / sensor budget", delta)
        block = expected[index*6:index*6+6]
        for a, b, row in zip(wave.rows(n, low), wave.rows(n, high), block, strict=True):
            assert a == b == row, (a, b, row)
            _, sign, s, v, ell, j, m = row[:7]
            verify_swing(n, sign, s, v, ell, j, m)
            if j+m <= v:
                assert row[10] and row[-3:] == (n, j, s)
            else:
                assert row[10:] == (0, 0, 0, 9)
            if details:
                print("tests.csv", *row)
    print("536 verified six last failures and", len(expected), "trajectory rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    trajectories(check_last(args.details), args.details)
