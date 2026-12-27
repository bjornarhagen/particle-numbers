"""289. Check exact thresholds by bit length and cleared denominators."""
import argparse
import csv
from fractions import Fraction as Q
from math import comb
from pathlib import Path


def read(label, header):
    with (Path(__file__).with_name(label+".csv")).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == header.split()
        return list(table)


def verify():
    data = read("bounds", "d D C uniform spaced cheb passed")
    assert len(data) == 12
    for d, row in enumerate(data, 1):
        D = Q(sum(k*k for k in range(d+1)), 48)
        C = 24+3*(D+5)
        def minimum(exponent, floor):
            rhs = C * 2**exponent
            j = max(floor, (int(rhs).bit_length()+1)//2)
            assert 2**(2*j) > rhs and j >= floor >= 2
            assert j == floor or 2**(2*j-2) <= rhs
            return j
        n = 4*d
        poly = sum(comb(n, i)*4**(n-i)*15**(i//2) for i in range(0, n+1, 2))
        assert 0 < poly <= 2**(3*n)
        # Rotate the reflection axis in half-cell increments.
        for i in range(n):
            turns = Q(d*(2*i+1), n)
            assert (turns-Q(1 if i % 2 == 0 else 3, 4)).denominator == 1
        assert tuple(map(Q, row)) == (d, D, C, minimum(20*d, 3+2*d),
                                      minimum(n, 3), poly, 1)
        if d == 2:
            assert C == Q(629, 16) < 40
            assert int(row[3]) <= 24 and int(row[4]) <= 9

    names = """force gain variations uniform spaced membership arcs lobes margin
               error gap inverse shift derivative launch small_energy sup growth
               bootstrap transfer energy_gap barrier""".split()
    assert read("controls", "name passed") == [[key, "1"] for key in names]
    assert 209 < 14*16 and 2*6 == 12 and 7*2 < 16 and 4*16 < 8*9
    assert 28 < 5*6 and 1 < 2*(1-Q(1, 16))
    assert 164969131086693*10000 <= 11723*2**47 <= 165003759260517*10000
    assert 19*11723 > 20*10000 > 0
    # cos theta = -19/20.  v = sin(theta) (2 - 19b/10).
    assert 39*(200000-19*11723)**2 > 7**2*400*1000**2
    assert 5**2 > 24 == 7**2-5**2
    assert 32223**2 < 11*10**8 and 440*10000 < 24*512**2
    assert 2*21723 < 50000 and 2*2*125 == 5*100 and 22*125 < 7*512
    assert 50*2**36 < 2**42
    assert 880 < 2**14 and 4*2**56+1280 < 2**70
    assert 2**56 > 100 and 31723+100 < 40000
    assert 88*36 < 7*9390
    assert 7+44*16 < 9*112 and 30 < 2**14
    assert 3*31**2*16 < 2*273*100 and 273 < 128*2+32
    assert 3**13 < 2**21
    assert 100+8*61**2 < 3*256*100
    assert 16*22*10**6 < 7*2**28
    assert 952**2 > 905000 and 953**2 < 939000
    print("289 verified", len(data), "degrees", len(names), "controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    arg = argparse.ArgumentParser()
    arg.add_argument("--details", action="store_true")
    arg.add_argument("--replay", action="store_true")
    arg.parse_args()
    verify()
