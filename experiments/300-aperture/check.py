"""300. Independent verification by balanced digits and analytic blur coefficients."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path


def read(name, header):
    with Path(__file__).with_name(name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        for row in rows:
            yield tuple(map(Q, row))


def digits(n):
    places = weight = 0
    while n:
        n, remainder = divmod(n+1, 3)
        places += 1
        weight += remainder != 1
    return places, weight


def pixels():
    table = read("pixels.csv", "q compare_first blur_first first_zero_allowed at_first at_next")
    for q, row in zip((4, 8, 16, 32, 64), table, strict=True):
        first = 3*q//4
        a, b = ((-1)**n * Q(q-n, q)**2 for n in (first, first+1))
        assert abs(a) == Q(1, 16) > abs(b) and a*b <= 0
        assert row == (q, 2*q, first-1, first, a, b)


def sparse(details):
    table = read("sparse.csv", "depth degree sum_squared hits false first_miss max_other "
                 "ideal_hits ideal_false blur_hits blur_false top_blur top_shift shift_length")
    for j, row in zip(range(1, 10), table, strict=True):
        d = (3**j-1)//2
        q = 4*3**(j-1)
        squares = 1
        top = q//4
        for n in range(1, 3**j+1):
            places, weight = digits(n)
            ideal = Q(1, 2**weight)
            finite = ideal if places <= j else 0
            assert places <= j+1 and (places <= j) == (n <= d)
            squares += 2*finite**2
            target = n in {3**k for k in range(j+1)}
            assert (ideal > Q(3, 8)) == target
            assert (finite > Q(3, 8)) == (target and n <= top)
            assert (finite*(1-Q(n, q)) > Q(3, 8)) == (target and n < top)
            if n == top:
                assert finite*(1-Q(n, q)) == Q(3, 8)
                assert Q(n, 2*top) == Q(1, 2)
            if n in (3, 4):
                assert abs(ideal-Q(3, 8)) == Q(1, 8)
        assert squares == Q(3, 2)**j
        largest = Q(1, 4) if j >= 2 else 0
        assert row == (j, d, squares, j, 0, 3**j, largest, j+1, 0, j-1, 0,
                       Q(3, 8), Q(-1, 2), Q(1, 2))
        if details:
            print("depth", j, "degree", d, "first missed power", 3**j)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    pixels()
    sparse(parser.parse_args().details)
    print("300 checked five blurs, nine products and all planned boundary cases")
