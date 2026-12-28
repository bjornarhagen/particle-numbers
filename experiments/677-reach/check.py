"""Fourier propagation and signed ray crossings with a chord error bound."""

import argparse
import csv
from cmath import exp
from functools import lru_cache
from itertools import product
from math import pi, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def rows(file, fields):
    with (ROOT/file).open(newline="") as f:
        r = csv.reader(f)
        assert next(r) == fields.split()
        for row in r:
            yield tuple(map(int, row))


@lru_cache(64)
def basis(k, n):
    return [exp(1j*tau*(j+.31)*k/n) for j in range(n)]


def count(coeff, margin):
    second = sum(j*j*abs(a) for j, a in coeff.items())
    n = 512
    while n <= 65536:
        points = [0j]*n
        for k, a in coeff.items():
            for i, z in enumerate(basis(k, n)):
                points[i] += a*z
        result = 0
        z = points[-1]
        bound = margin+second*(tau/n)**2/8+1e-11
        for w in points:
            d = w-z
            v = d.conjugate()*z
            h = min(1., max(0., -v.real/(abs(d)**2))) if d else 0.
            if abs(z+h*d) <= bound:
                break
            if (z.imag > 0) != (w.imag > 0) and v.imag*d.imag < 0:
                result += 1 if d.imag > 0 else -1
            z = w
        else:
            return result
        n *= 2
    raise AssertionError("chord enclosure inconclusive")


def pair(t, k, sign, repaired, force=False):
    if not k:
        return (count({0: 1}, 0),)*2
    eta = abs(exp(1j*t).imag)/(400*k)
    end = {0: .5, k: (1+sign*eta)/2, -k: (1-sign*eta)/2}
    if repaired:
        assert k != 1
        end[1] = end[-1] = .125
    source = {j: a*exp(1j*j*j*t) for j, a in end.items()}
    def evolve(time):
        return {j: a*exp(-1j*time*j*j) for j, a in source.items()}
    assert max(abs(evolve(t)[j]-a) for j, a in end.items()) < 1e-13
    assert max(abs(evolve(pi)[j]-(-1)**j*a) for j, a in source.items()) < 1e-12
    return count(evolve(0), 0 if force else eta), count(evolve(t), eta/4)


def check(details):
    trials = rows("tests.csv", "p q target repair launch later")
    controls = rows("controls.csv", "p q k sign fixed before after")
    n = corrected = 0
    for p, q in [(1, 12), (1, 9), (1, 4), (1, 2), (3, 4), (50001, 100000), (11, 12), (0, 0)]:
        t = pi*(p/q if q else sqrt(2)-1)
        for k in range(-8, 9):
            use = False
            if k:
                h = abs(exp(1j*(t*k*k)).imag)
                cutoff = abs(exp(1j*t).imag)/abs(100*k)
                assert abs(h-cutoff) > 1e-10
                use = h < cutoff
            corrected += use
            result = pair(t, abs(k), 1 if k > 0 else -1, use)
            assert result == (0, k)
            assert next(trials) == (p, q, k, int(use), *result)
        for k, sign, e in product(range(1, 9), (-1, 1), (0, 1)):
            if q and (p*k*k) % q == 0:
                before, after = pair(t, k, sign, e, not e)
                assert (before, after) == (0 if e else k*sign, k*sign)
                assert next(controls) == (p, q, k, sign, e, before, after)
                n += 1
    assert next(trials, None) is next(controls, None) is None
    # Inverse-square comparison with the slightly looser time bound 1.61.
    from fractions import Fraction as F
    assert (F(100, 401)**2-2*F(161, 100)/500) > F(4, 17)**2
    assert F(1, 4)+F(3, 16) < F(12, 25) and 64*12**2 < 15*25**2
    if details:
        print("Repaired nonzero trials", corrected)
    print("677 verified 136 target trials and", n, "resonance cases")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
