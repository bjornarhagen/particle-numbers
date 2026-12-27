"""Replay with finite products on the circle and Parseval's identity."""

import argparse
import csv
from math import cos, floor, fsum, isqrt, log2, pi, remainder, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def load(name, head):
    with (ROOT/name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == head.split()
        return [tuple(map(int, row)) for row in rows]


def harmonics(d, kind):
    """Explicit coefficients, independent of a circuit implementation."""
    signs = []
    for a in range(d):
        signs.append(sum((((a & b).bit_count() % 2) << b) for b in range(d)))
    # Stripping the local phase leaves these Walsh rows in case 3.
    for i, row in enumerate(signs):
        assert all((row ^ prev).bit_count() == d//2 for prev in signs[:i])
    terms = []
    for a in range(d):
        for b in range(d):
            phase = (1j)**(b % 4)
            if kind == 0:
                x = int(a+b == 0)
            elif kind == 1:
                x = 1/d
            elif kind == 2:
                x = int(a == b)/isqrt(d)
            else:
                x = (1-2*((signs[a] >> b) & 1))/d
            terms.append(phase*x)
    k = sum(z != 0 for z in terms)
    assert k == (1, d*d, d, d*d)[kind]
    assert {abs(z)**2 for z in terms if z} == {1/k}
    assert min(k, d)/k == (1, 1/d, 1, 1/d)[kind]
    # Unit outer products in 0 and 1. In 2 and 3 all d rows are
    # orthogonal with equal squared norm, so the rank is d.
    norms = [sum(abs(z)**2 for z in terms[j:j+d]) for j in range(0, d*d, d)]
    if kind < 2:
        assert all(x == terms[:d] or not any(x)
                   for x in (terms[j:j+d] for j in range(0, d*d, d)))
        rank = 1
    else:
        assert set(norms) == {1/d}
        rank = d
    return terms, k, rank


def field(d, kind, z):
    """Factor each sum using the binary digits of the register indices."""
    size = d*d
    levels = range(d.bit_length()-1)
    for j in range(size):
        w = (j+size//4) % size   # i^b = i^(ad+b)
        if kind == 0:
            yield 1/d
        elif kind == 1:
            yield int(w == 0)
        elif kind == 2:
            value = 1
            for bit in levels:
                value *= 1+z[(w*(d+1) << bit) % size]
            yield value/(d*isqrt(d))
        else:
            value = 1
            for bit in levels:
                x, y = z[(w*d << bit) % size], z[(w << bit) % size]
                value *= 1+x+y-x*y
            yield value/size


def error(values, step):
    # For the launch this equals the coefficient error after inversion.
    return sqrt(fsum(remainder(x.real, step)**2 + remainder(x.imag, step)**2
                     for x in values))


def replay(details):
    saved = load("tests.csv", "q kind p K rank integer complex modes vector field "
                 "full direct fft mode_error site_error velocity_error")
    controls = load("controls.csv",
                    "q s brightness_gap complex_gap alias_gap velocity_gap lower_bits")
    assert len(saved) == 64 and len(controls) == 16
    tests, refs = [], []
    worst = 0.
    margin = 1.
    for q in range(4, 17, 4):
        size = 2**q
        d = isqrt(size)
        z = [complex(cos(2*pi*j/size), sin(2*pi*j/size)) for j in range(size)]
        for kind in range(4):
            c, k, rank = harmonics(d, kind)
            u = list(field(d, kind, z))
            assert abs(fsum(abs(t)**2 for t in u)-1) < 1e-11
            # Cross-check several inverse coefficients by direct sums.
            for n in (0, 1, d+1, size-1):
                x = sum(t*z[(-n*j) % size] for j, t in enumerate(u))/d
                worst = max(worst, abs(x-c[n]))
            for p in range(4, 17, 4):
                step = 4/2**p
                errors = (error(c, step), error(u, step),
                          error((-5*t/4 for t in u), step))
                for e, count in zip(errors, (k, size, size)):
                    assert e <= step*sqrt(count/2)+1e-10
                    if p == 16:
                        assert e < .0111
                if p >= 12:
                    assert errors[0] == 0
                if q == 16 and p == 4:
                    target = (int(kind != 0), int(kind != 1), 1.25*int(kind != 1))
                    assert max(abs(a-b) for a, b in zip(errors, target)) < 1e-10
                    assert (max(map(abs, u)) == 1 if kind == 1 else
                            max(map(abs, u))*1.25 < step/2)
                    assert kind == 0 or max(map(abs, c)) < step/2
                real = p
                field_bits = 2*size*real
                mode_bits = size.bit_length()+k*((size-1).bit_length()+2*real)
                assert (mode_bits < field_bits) == (kind in (0, 2))
                stages = (size-1).bit_length()
                operations = sum((size >> i)*(1 << (i-1))
                                 for i in range(1, stages+1))
                display = tuple(floor(e*10**6+.5) for e in errors)
                margin = min(margin, *(.5-abs(e*10**6-n) for e, n in zip(errors, display)))
                tests.append((q, kind, p, k, rank, q, 2*p, mode_bits, field_bits,
                              field_bits, 2*field_bits, k*size, operations, *display))
                if details:
                    print(q, kind, p, mode_bits, field_bits, *errors)
        for s in range(4, 17, 4):
            # Orthogonal unit modes, equal intensities, alias by periodicity.
            gaps = (0, round(sqrt(2)*10**6), 0, 2500000)
            dimension = 2*size-2
            bits = dimension*log2(1/sqrt(2)/(4*2**(-s)))
            assert abs(bits-round(bits)) < 1e-8
            refs.append((q, s, *gaps, round(bits)))
    assert worst < 1e-9
    print("max selected inverse error", worst, "display margin in millionths", margin)
    for actual, expected in zip(saved+controls, tests+refs, strict=True):
        assert actual == expected, (actual, expected)
    print("546 checked", len(tests), "round trips and", len(refs), "controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    replay(parser.parse_args().details)
