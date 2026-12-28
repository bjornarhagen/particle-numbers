"""Independently propagate sampled profiles by a radix-two Fourier transform."""

import argparse
import csv
from cmath import exp
from functools import cache
from itertools import product
from fractions import Fraction
from math import acos, comb, pi, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
M = 256


@cache
def roots(n):
    return tuple(exp(-1j*tau*j/n) for j in range(n//2))


def fft(x):
    if len(x) == 1:
        return x
    a = fft(x[::2])
    b = [w*v for w, v in zip(roots(len(x)), fft(x[1::2]))]
    return [u+v for u, v in zip(a, b)]+[u-v for u, v in zip(a, b)]


def propagate(h, tick):
    # The negative frequency representative gives the same phase at these times.
    spec = [z*exp(-1j*((j*j*tick) % 4)*pi/2) for j, z in enumerate(h)]
    return [z.conjugate()/M for z in fft([v.conjugate() for v in spec])]


def crossings(path, threshold):
    assert min(map(abs, path)) > threshold
    count = 0
    # Rotate the test ray away from the repeated endpoints.
    prev = path[-1]*(1+.213j)
    for z in path:
        here = z*(1+.213j)
        if (prev.imag > 0) != (here.imag > 0):
            x = (here.real*prev.imag-prev.real*here.imag)/(prev.imag-here.imag)
            if x > 0:
                count += 1 if here.imag > 0 else -1
        prev = here
    return count


def wave(n, signs, mask):
    result = []
    for j in range(M):
        cell, rem = divmod(2*n*j, M)
        v = rem/M
        # Cubic phase written in coordinates centered at the midpoint.
        d = v-.5
        p = exp(1j*tau*(.5+1.5*d-2*d**3))
        index = cell % n
        even = p.imag if signs >> index & 1 else -p.imag
        odd = (p.real-1) if mask >> index & 1 else 0.
        result.append(complex(1, even+(-odd if cell >= n else odd)))
    return result


def table(name, header):
    with (ROOT/name).open(newline="") as f:
        tab = csv.reader(f)
        assert next(tab) == header.split()
        for row in tab:
            yield tuple(map(int, row))


def intermediate_turns(details):
    """After-plan test of all intermediate changes of the two-sine winding."""
    coeff = (3, -72, 612, -2272, 3008, 2816, -12288, 12288, -4096)

    def poly(u):
        return sum(c*u**i for i, c in enumerate(coeff))

    # Nine exact values suffice to check an identity of degree at most eight.
    for i in range(9):
        u = Fraction(i, 8)
        p = 8*u*u-8*u+1
        assert poly(u) == 4*(p*p-u)*(1-u)*(4*u-1)**2-p**4
    # Coefficients of (8+8v)^8 poly((a+bv)/(8+8v)).
    for a, b, expected in [(0, 1, "++++++---"), (1, 2, "---------"),
                           (2, 4, "--------0"), (4, 6, "0++++----"), (6, 8, "-------0-")]:
        signs = ""
        for i in range(9):
            value = sum(c*8**(8-j)*comb(j, h)*a**(j-h)*b**h*comb(8-j, i-h)
                        for j, c in enumerate(coeff) for h in range(min(j, i)+1))
            signs += "0" if not value else "+" if value > 0 else "-"
        assert signs == expected
    assert poly(Fraction(1, 2)) == 0
    for a, b in [(4, 6), (0, 1)]:
        lo, hi = Fraction(a, 8)+Fraction(1, 100000), Fraction(b, 8)
        assert poly(lo) > 0 > poly(hi)
        for _ in range(55):
            mid = (lo+hi)/2
            if poly(mid) > 0:
                lo = mid
            else:
                hi = mid
        if details:
            print("Additional crossing as fraction of quarter period", 2*acos(sqrt(mid))/pi)
    for j in range(101):
        t = tau*j/400
        for s in (-1, 1):
            values = [1+s*((z-1/z)*exp(-1j*t)+(z*z-1/z**2)*exp(-4j*t)/2)
                      for z in roots(4096)+tuple(-v for v in roots(4096))]
            if j == 50:
                assert min(map(abs, values)) < 1e-12
            else:
                # The FFT roots run clockwise.
                expected = -1 if 43 <= j < 50 else 1 if j >= 81 else 0
                assert crossings(values, .001) == -s*expected


def check(details):
    rows = table("tests.csv", "size signs mask launch quarter half third full")
    for n in range(1, 6):
        responses = {}
        for signs, mask in product(range(1 << n), repeat=2):
            samples = wave(n, signs, mask)
            spec = fft(samples)
            path = [propagate(spec, t) for t in range(5)]
            assert max(abs(a-b) for a, b in zip(path[4], samples)) < 1e-12
            assert max(abs(b-path[1][j-M//2]) for j, b in enumerate(path[3])) < 1e-12
            answer = tuple(crossings(f, .999999) for f in path)
            assert next(rows) == (n, signs, mask, *answer)
            assert answer[1] == 2*(signs & mask).bit_count()-mask.bit_count()
            responses.setdefault(signs, []).append(answer[1])
        assert len({tuple(x) for x in responses.values()}) == 2**n
        assert set(x[-1] for x in responses.values()) == set(range(-n, n+1, 2))
        for j in range(n):
            assert all((r[1 << j] == 1) == bool(i & (1 << j)) for i, r in responses.items())
        if details:
            print(n, "slots,", len(responses), "rows,", n+1, "all-on totals")
    assert next(rows, None) is None

    controls = table("controls.csv", "second first offset step winding")
    for s, f, e, t in product((-1, 1), (-1, 0, 1), (-1, 0, 1), range(5)):
        time = e/32+t*pi/2
        coeff = {0: 1, 1: f, -1: -f, 2: s/2, -2: -s/2}
        def samples(power):
            for j in range(601):
                x = tau*(j+.4)/601
                yield sum(a*exp(1j*(k*x-k**power*time)) for k, a in coeff.items())
        trial = crossings(list(samples(2)), .15)
        assert next(controls) == (s, f, e, t, trial)
        assert crossings(list(samples(1)), .15) == 0
        if s == f:
            assert [abs(a)**2 for a in coeff.values()] == [1, 1, 1, .25, .25]
    assert next(controls, None) is None
    z = exp(-1j*pi/6)
    assert abs(1-1j*(z-1/z)) < 1e-12
    intermediate_turns(details)
    print("675 verified 1,364 mask pairs, 90 two-sine controls and rigid translations")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
