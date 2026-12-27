"""Sample the ring at the actual angles and recover one digit per shift."""

import csv
from math import asin, cos, floor, log2, pi, sin, sqrt, tau
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
Q = 1024


def encode(m):
    k = m//2
    i = np.arange(k)
    n = (5*i+3) % m+m*((29*i*i+17*i-1) % Q)
    c = (1+i/k)/m*np.exp(1j*tau*((7*i*i+1) % 17)/17)
    assert len(np.unique(n % m)) == k and np.sum(abs(c)) < .75
    return n, c


def phasors(sites, labels, N):
    # Reduce the nominal angles using integers before adding any jitter.
    return np.exp((1j*tau/N)*((sites[:, None]*labels) % N))


def observation(m, r, t, beta, T, bits, case, n, c):
    N = Q*m
    seq = []
    j = np.arange(m)
    errors = []
    for level in range(t+1):
        sites = Q*j+(Q//r**level if level else 0)
        sigma = -1 if case == 2 else 1
        phase = 0.
        if level and case:
            phase = beta*(sigma if case <= 2 else (-1)**level)
        base = np.exp(1j*phase)*phasors(sites, n, N)
        ideal = base @ c
        data = ideal.copy()
        if case in (1, 2):
            delta = asin(.99*T*m)
            angle = sigma*delta*(1 if level else -1)
            data += base[:, 0]*c[0]*(cos(delta)*np.exp(1j*angle)-1)
            assert np.max(abs(abs(data-ideal)-.99*T)) < 1e-11
        if case == 3:
            shifts = (-1)**(j+level)*.49*T/N
            data = (base*np.exp(1j*shifts[:, None]*n)) @ c
        if case == 4:
            scale = 1 << bits
            data = (np.floor(scale*data.real+.5)+1j*np.floor(scale*data.imag+.5))/scale
        if case == 5:
            extra = np.exp(1j*phase)*phasors(sites, n[:1]+1, N)[:, 0]
            data += .48*T*extra
        if case in (3, 5):
            angles = (j*j+5*j*level+level*level) % 19
            data += (.50 if case == 3 else .51)*T*np.exp(1j*tau*angles/19)
        errors.append(float(max(abs(data-ideal))))
        seq.append(data)
    assert max(errors) < T
    return np.array(seq), max(errors)


def decode(readings, r):
    grids, m = readings.shape
    spectra = np.fft.fft(readings, axis=1)/m
    buckets = np.flatnonzero(abs(spectra[0]) > 1/(2*m))
    estimates = spectra[0, buckets]
    labels = buckets.copy()
    place = m
    for level in range(1, grids):
        cross = spectra[level, buckets]*estimates.conjugate()
        angle = np.angle(cross)/tau
        digit = np.floor(r*angle-labels/place+.5).astype(int) % r
        labels += digit*place
        place *= r
    return dict(zip(map(int, labels), estimates, strict=True))


def distance(a, b):
    return sqrt(sum(abs(a.get(j, 0)-b.get(j, 0))**2 for j in a.keys() | b.keys()))


def tick(x):
    return floor(x*10**10+.5)


def collisions(m, r, t, beta, T):
    N = m*Q
    A = 1/m
    angle = pi/r-beta
    positions = np.concatenate([Q*np.arange(m)+(Q//r**i if i else 0)
                                for i in range(t+1)])

    def data(wave, drift):
        result = np.zeros(len(positions), dtype=complex)
        for label, coeff in wave.items():
            result += coeff*phasors(positions, np.array([label]), N)[:, 0]
        result[-m:] *= np.exp(1j*drift)
        return result

    left = {1: A}
    tests = [
        ({}, left, 0),
        (left, {1+N//r: A*np.exp(-1j*angle)}, beta),
        (left, {1+N//r: A}, pi/r),
        ({1: A, 1+N//4: 1j*A}, {1+N//2: A, 1+3*N//4: 1j*A}, 0),
    ]
    first = []
    for number, (x, y, drift) in enumerate(tests, 1):
        a, b = data(x, drift), data(y, -drift)
        center = (a+b)/2
        radius = max(np.max(abs(a-center)), np.max(abs(b-center)))
        gap = distance(x, y)
        assert gap > 0
        if number < 3:
            first.append(radius)
        else:
            assert radius < 1e-11
        yield number, tick(radius), tick(gap)
    assert abs(min(first)-T) < 1e-11


def simulate():
    tests, controls = [], []
    worst = 0.
    for m in (16, 64, 256):
        n, c = encode(m)
        strong = dict(zip(n, c, strict=True))
        for r, t in ((2, 10), (4, 5), (32, 2), (1024, 1)):
            assert r**t == Q
            for g in (0, 1):
                beta = g*pi/(4*r)
                T = min(.5, sin((pi/r-beta)/2))/m
                p = floor(log2(1/(sqrt(2)*T)))+1
                for case in range(6):
                    samples, eta = observation(m, r, t, beta, T, p, case, n, c)
                    result = decode(samples, r)
                    wrong = len(result.keys() ^ strong.keys())
                    actual = strong.copy()
                    if case == 5:
                        actual[int(n[0])+1] = .48*T
                    a, b = distance(result, strong), distance(result, actual)
                    worst = max(worst, a/T)
                    assert not wrong and a <= eta+1e-11
                    tests.append((m, r, g, case, samples.size, p, 2*(p+2)*samples.size,
                                  len(result), wrong, tick(T), tick(a), tick(b)))
                for row in collisions(m, r, t, beta, T):
                    controls.append((m, r, g, *row))
    print("largest strong error divided by threshold", worst)
    return tests, controls


if __name__ == "__main__":
    tests, controls = simulate()
    head = "M r g case sites p bits found wrong T strong total"
    for path, fields, rows in (("tests.csv", head, tests),
                               ("controls.csv", "M r g code radius full", controls)):
        with (ROOT/path).open("w", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(fields.split())
            out.writerows(rows)
        print(path, len(rows))
