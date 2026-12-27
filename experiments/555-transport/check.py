"""Replay from a time expansion of the raw field, with a larger spatial grid."""

import argparse
import csv
from math import exp, floor, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def inputs(L, case, code):
    if code in (10, 11) or code < 0 and case == 0:
        pulse = [1]+[0]*(L-1)
        return pulse, pulse
    if code in (5, 6, 7, 8):
        x = [1]*(L//2)+[0]*(L//2)
        return (x, x[::-1]) if code % 2 else (x[::-1], x)
    if code >= 0 or case == 1:
        return [1]*L, [1]*L
    if case == 2:
        return [1, -1]*(L//2), [1]*L
    return ([-1, 0, 1]*L)[:L], ([1, 1, 0]*L)[:L]


def series(L, x, y, t, added, standing):
    size = 128*L
    labels = np.arange(size)
    labels[size//2:] -= size
    f = np.zeros(size, dtype=complex)
    f[0] = 1.
    v = np.zeros_like(f)
    for band, source in ((2, x), (8, y)):
        for j, datum in enumerate(source):
            k = band*L+j
            f[k] = datum/L
            v[k] = -f[k]*(.25+2j*k/5)
    if standing:
        v = -5*f/4
    f[10*L] += added
    terms = [f, t*v]
    sites, squares = [], []
    linear = t**2*(1-4*labels**2/25)
    for j in range(39):
        # Keep reversed angular order, so FFT maps harmonics to samples.
        sites.append(np.fft.fft(terms[j]))
        current = sum(sites[n]*sites[j-n] for n in range(j+1))
        squares.append(current)
        cube = sum(squares[n]*sites[j-n].conjugate() for n in range(j+1))
        force = linear*terms[j] - t**2*np.fft.ifft(cube)
        damping = t*(j+1)*terms[j+1]/2
        terms.append((force-damping)/((j+1)*(j+2)))
    return labels, [sum(terms[:cut+1]) for cut in (32, 40)]


def integral(w, h):
    # Integrate powers of s and h−s. At order k collect all splits
    # 2i+j=k with weights (−(wh)^2)^i (−h(1/4+iw))^j /(k+2)!.
    b = -(w*h)**2
    powers = np.ones_like(w, dtype=complex)
    terms = []
    fac = 1.
    total = np.zeros_like(powers)
    for k in range(45):
        val = powers+(b*terms[k-2] if k >= 2 else 0)
        terms.append(val)
        fac *= k+2
        total += val/fac
        powers = powers*(-h*(.25+1j*w))
    return 2*exp(-h/4)*h*h*total


def bits(tolerance):
    count = 0
    while 2**(-2*count) > 2*tolerance**2:
        count += 1
    return count


def check_case(L, pair, sign, code, verbose):
    x, y = inputs(L, pair, code)
    truth = np.array([sum(x[j]*y[r-j] for j in range(L) if 0 <= r-j < L)
                      for r in range(2*L-1)])
    h = 1/(128*L**2) if code == 0 else sqrt(1/(576*L))
    a = min(h, 1/(4.8*L))
    gain = h*a/L**2
    nbits = bits(gain/16)
    oldbits = bits(1/(131072*L**6))
    labels, approximations = series(L, x, y, h+sign*a/(128*L), sign*gain/32,
                                     code in (0, 1, 2, 5, 6))
    m = 32*L
    idx = np.arange(10*L, 12*L-1)
    if code in (0, 1, 3, 5, 6):
        divisor = h*h/L**2
    else:
        divisor = integral(2*idx/5, h)/L**2
        assert np.all(np.abs(divisor) >= .7*gain)
        if code == 9:
            divisor *= 101/100
    scores = []
    for coeff in approximations:
        if code in (10, 11):
            raw = np.fft.fft(coeff)[::4]
            scale = 2**(24 if code == 10 else nbits)
            rounded = (np.floor(raw.real*scale+.5)+1j*np.floor(raw.imag*scale+.5))/scale
            value = np.fft.ifft(rounded)[idx]
        else:
            shifted = coeff*np.exp(1j*labels*sign*gain/(1024*L))
            value = shifted.reshape(4, m).sum(axis=0)[idx]
            value[0] += sign*gain/16
        scores.append(-(value/divisor).real)
    z = scores[-1]
    decoded = np.floor(z+.5)
    if code in (10, 11):
        assert np.array_equal(decoded, np.floor(scores[0]+.5))
        change = 0.
    else:
        change = float(max(abs(scores[1]-scores[0])))
    misses = int(np.count_nonzero(decoded-truth))
    error = float(max(abs(z-truth)))
    low, high = (z*64*L/(64*L+r) for r in (1, -1))
    calibrated = float(max(max(abs(low-truth)), max(abs(high-truth))))
    if verbose:
        print("L,pair,sign,code", L, pair, sign, code, "miss", misses,
              "middle", float(z[L-1]), "error", error, "cal", calibrated)
    if code >= 0:
        row = (L, code, int(decoded[0]), floor(1000*z[L-1]+.5), misses)
    else:
        assert error < .45 and calibrated < .5 and not misses
        row = (L, pair, sign, nbits, oldbits, int(decoded[0]), int(decoded[L-1]),
               int(decoded[-1]), misses, floor(error*1000+.5), floor(calibrated*1000+.5))
    return row, change, float(z[L-1])


def compare(name, expected, columns, numeric):
    maximum = 0
    with (ROOT/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == columns.split()
        for row, fields in zip(expected, reader, strict=True):
            for i, (saved, x) in enumerate(zip(map(int, fields), row, strict=True)):
                delta = abs(saved-x)
                assert delta <= int(i in numeric), (name, row, fields)
                maximum = max(maximum, delta)
    assert len(expected) == 48
    print(name, len(expected), "max last-place difference", maximum)


def replay(verbose):
    tests, controls, missed = [], [], []
    largest = 0.
    for L in (2, 8, 32, 128):
        for pair in range(4):
            for sign in (0, -1, 1):
                row, delta, _ = check_case(L, pair, sign, -1, verbose)
                tests.append(row)
                largest = max(largest, delta)
        middle = []
        for code in range(12):
            row, delta, score = check_case(L, -1, 0, code, verbose)
            controls.append(row)
            middle.append(score)
            largest = max(largest, delta)
            if row[-1] and code in (0, 4, 7, 8, 11):
                missed.append(row)
            if not row[-1] and L == 128 and code in (1, 2, 3, 9, 10):
                missed.append(row)
        if L == 128:
            assert min(middle[5:7]) > 0
            lo = max((L-1)/(2*val) for val in middle[5:7])
            hi = min((L+1)/(2*val) for val in middle[5:7])
            print("common multiplier needs at least", lo, "and less than", hi)
            if lo < hi:
                missed.append("common multiplier available")
    print("largest smooth change", largest, "missed forecasts", missed)
    assert largest < .0001
    compare("tests.csv", tests, "L pair sign frac old_frac first middle last miss error cal", (9, 10))
    compare("controls.csv", controls, "L code first middle miss", (3,))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    replay(parser.parse_args().details)
