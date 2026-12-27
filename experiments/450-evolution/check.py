"""450. Audit the scan by grouping four magnitudes and summing geometric series."""
import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
U = 1 << 448
PAD = U >> 40
J = 400


def read(name, header, size):
    with (ROOT/name).open("r", newline="", encoding="ascii") as stream:
        titles, *body = csv.reader(stream)
    assert titles == header.split() and len(body) == size
    for line in body:
        values = tuple(map(int, line))
        assert len(line) == len(titles) and line == list(map(str, values))
        yield values


def constants():
    lower = error = 0
    for d in (2, 3):
        lower += sum(Fraction(4*(-1)**i, (2*i+1)*d**(2*i+1)) for i in range(256))
        error += Fraction(4, 513*d**513)
    p = int(lower*U)
    assert p == int((lower+error)*U)
    assert (2*256+1)**192 < 256**192*2**193
    delta = Fraction(10000, 2097152**2)
    a = 7*194481*delta
    b = 2801*194481*delta
    assert a < 4 and (2-a)*(8-a) > 8*(b+100*a)
    return p


P = constants()


@lru_cache(maxsize=2048)
def rate(mode, radius):
    if radius == 0:
        return mode**2*U
    r = 4*radius**2*U
    low, high = 0, mode**2*U+1
    target = r*mode**2*U
    while high-low > 1:
        mid = (low+high)//2
        if mid*(r+mid) <= target:
            low = mid
        else:
            high = mid
    assert low*(r+low) <= target < high*(r+high)
    return low


@lru_cache(maxsize=4096)
def rotate(turns, period):
    # Limit of (1+i*x/m)^m by repeated squaring with m=2^192.
    width = period*U
    a, b = U, 2*P*(turns % width)//(width << 192)
    assert 0 <= b < (7*U >> 192)
    for _ in range(192):
        a, b = (a*a-b*b)//U, 2*a*b//U
    return a, b


def group(radius):
    # (Four magnitudes, all orders and signs) replaces the point samples.
    rates = [rate(k, radius) for k in range(11)]
    shifts = [(rotate(-f, J), rotate(-f, 1)) for f in rates]
    result = []
    for modes in combinations_with_replacement(range(11), 4):
        count = 24 << (4-modes.count(0))
        for k in set(modes):
            count //= factorial(modes.count(k))
        x, y, u, v = U, 0, U, 0
        for k in modes:
            (a, b), (c, d) = shifts[k]
            x, y = (x*a-y*b)//U, (y*a+x*b)//U
            u, v = (u*c-v*d)//U, (v*c+u*d)//U
        result.append((count, sum(rates[k] for k in modes), x, y, u, v))
    assert len(result) == 1001 and sum(t[0] for t in result) == 21**4
    return result


def amplitudes(weighted, h):
    hx, hy = rotate(h, J)
    end_x, end_y = rotate(h, 1)
    ar = ai = br = bi = matches = 0
    for count, freq, x, y, u, v in weighted:
        # w = 1-z for z the per-tick rotation, in units of 1/U.
        a = U-(hx*x-hy*y)//U
        b = -((hy*x+hx*y)//U)
        norm = a*a+b*b
        if norm <= (U >> 80)**2:
            qr, qi = U, 0
            matches += count
        else:
            # 1-z^J computed independently over the full cycle.
            c = U-(end_x*u-end_y*v)//U
            d = -((end_y*u+end_x*v)//U)
            qr = U*(a*c+b*d)//(J*norm)
            qi = U*(a*d-b*c)//(J*norm)
        ar += count*qr
        ai += count*qi
        br += count*freq*qr
        bi += count*freq*qi
    return (ar, ai, br//U, bi//U), matches


def square_box(x, y, pad):
    lower = max(abs(x)-pad, 0)**2+max(abs(y)-pad, 0)**2
    upper = (abs(x)+pad)**2+(abs(y)+pad)**2
    return lower, upper


def label(a, b, c, d):
    # For r=|A|>=4 both r² ± 4r increase. Test squared endpoints.
    low, high = square_box(a, b, PAD)
    l, h = isqrt(low), isqrt(high)+1
    lo, hi = square_box(a+c, b+d, 2*PAD)
    left, right = 64*lo*U**2, 64*hi*U**2
    if h < 4*U or left > (h*(h+4*U))**2:
        return 0
    if l >= 4*U:
        if right < (l*(l-4*U))**2:
            return 0
        if (h*(h-4*U))**2 <= left and right <= (l*(l+4*U))**2:
            return 1
    return -1


def check(details):
    rows = iter(read("tests.csv", "moving R n realA imagA realB imagB prime call", 1310))
    summaries = iter(read("controls.csv", "moving R inputs missed_primes wrong_primes open", 14))
    radii = [0]+[1 << k for k in (0, 6, 8, 10, 11, 12, 13, 14, 16, 17, 21)]
    defects, reported = {}, []
    for moving in (0, 1):
        for radius in (radii[:2] if moving else radii):
            packed = group(radius)
            last = 10 if moving and radius == 0 else 100
            lost, extras, unknown = [], [], []
            for n in range(1, last+1):
                row = next(rows)
                assert row[:3] == (moving, radius, n)
                h = rate(n, radius) if moving else n*U
                values, matches = amplitudes(packed, h)
                for z, saved in zip(values, row[3:7]):
                    half = U >> 17
                    assert (2*saved-1)*half <= z-PAD and z+PAD < (2*saved+1)*half
                if moving and n <= 10:
                    # One n-mode with three zero modes always matches.
                    assert matches >= 8
                if radius == 0:
                    # Independent shell check, including the even part.
                    m = h//U
                    while m % 2 == 0:
                        m //= 2
                    sigma = sum(v for v in range(1, m+1) if not m % v)
                    expected = sigma*(8 if m*U == h else 24)
                    assert matches == expected
                    assert all(abs(x-y) <= PAD for x, y in
                               zip(values, (matches*U, 0, matches*h, 0)))
                    if n in (15, 23):
                        assert matches == 192
                prime = int(n > 1 and all(n % j for j in range(2, isqrt(n)+1)))
                call = label(*values)
                assert (prime, call) == row[7:]
                if call < 0:
                    unknown.append(n)
                elif prime != call:
                    (lost if prime else extras).append(n)
                if moving and radius == 0 and call:
                    reported.append(("moving", n))
                if not moving and n == 2 and radius in (65536, 131072):
                    a, b, c, d = values
                    defects[radius] = square_box(c-2*a, d-2*b, 3*PAD)
            row = next(summaries)
            assert row == (moving, radius, last, len(lost), len(extras), len(unknown))
            if details:
                print("450 moving, radius", moving, radius, "missed", lost,
                      "wrong primes", extras, "open", unknown)
            if unknown:
                reported.append(("open", moving, radius, unknown))
            if radius == 1:
                if len(lost) < 13:
                    reported.append(("half", moving))
                if 97 not in lost:
                    reported.append(("97", moving))
            if not moving:
                if radius == 4096 and 2 not in lost:
                    reported.append(("two", radius))
                clean = radius == 0 or radius >= 8192
                if not unknown and clean == bool(lost or extras):
                    reported.append(("any errors", radius))
    assert not list(rows) and not list(summaries)
    x, X = defects[65536]
    y, Y = defects[131072]
    if x*10000 <= Y*399**2 or X*10000 >= y*401**2:
        reported.append("quartering")
    print("450 checked 1310 readings and 14 controls from 1001 groups each")
    print("450 missed predictions", reported)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    check(cli.parse_args().details)
