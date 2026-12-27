"""Solve for the forced residual after removing free translation or standing waves."""

import csv
from math import ceil, log2, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def arrays(n, kind):
    j = np.arange(n)
    ones = np.ones(n, dtype=int)
    if kind == 0:
        return (j == 0).astype(int), (j == 0).astype(int)
    if kind == 1:
        return ones, ones
    if kind == 2:
        return 1-2*(j % 2), ones
    if kind == 3:
        return j % 3-1, (j*j+2*j+2) % 3-1
    first = (j < n//2).astype(int)
    return (first, 1-first) if kind == 4 else (1-first, first)


def propagate(u, v, omega, t, count):
    # In the scaled field U the free solution has initial derivative v+u/4.
    active = np.flatnonzero((u != 0) | (v != 0))
    w = omega[active]
    x, p = u[active], v[active]+.25*u[active]
    w2 = omega**2

    def whole(s, z):
        y = z.copy()
        y[active] += np.cos(w*s)*x + s*np.sinc(w*s/np.pi)*p
        return y

    def acceleration(s, z):
        y = whole(s, z)
        values = np.fft.ifft(y, norm="forward")
        force = np.fft.fft(values*np.abs(values)**2, norm="forward")
        return (17/16)*y-w2*z-np.exp(-s/2)*force

    z, speed = np.zeros_like(u), np.zeros_like(v)
    h = t/count
    for j in range(count):
        mid = (j+.5)*h
        a = acceleration(j*h, z)
        v2 = speed+h/2*a
        b = acceleration(mid, z+h/2*speed)
        v3 = speed+h/2*b
        c = acceleration(mid, z+h/2*v2)
        v4 = speed+h*c
        d = acceleration((j+1)*h, z+h*v3)
        z += h/6*(speed+2*(v2+v3)+v4)
        speed += h/6*(a+2*(b+c)+d)
    return np.exp(-t/4)*whole(t, z)


def response(w, h):
    # Integrate both exponentials in the sine kernel.
    plus = -np.expm1(-(.25+2j*w)*h)/(.25+2j*w)
    minus = -4*np.expm1(-h/4)
    phase = np.exp(1j*w*h)
    return np.exp(-h/4)*(phase*plus-phase.conjugate()*minus)/(1j*w)


def project(field, L, displacement, precision):
    m = 32*L
    if precision:
        samples = np.fft.ifft(field, norm="forward")[::2]
        unit = 2**precision
        values = (np.floor(unit*samples.real+.5)+1j*np.floor(unit*samples.imag+.5))/unit
        observed = np.fft.fft(values, norm="forward")
    else:
        frequencies = np.fft.fftfreq(len(field), 1/len(field))
        rotated = field*np.exp(1j*frequencies*displacement)
        observed = rotated[:m]+rotated[m:]
    return observed[10*L:12*L-1]


def experiment(L, kind, sign, code=-1):
    x, y = arrays(L, kind)
    target = np.convolve(x, y)
    h = 1/(128*L**2) if code == 0 else 1/(24*sqrt(L))
    a = min(h, 5/(24*L))
    gain = h*a/L**2
    frac = ceil(log2(8*sqrt(2)/gain))
    t = h+sign*a/(128*L)
    n = 64*L
    w = np.fft.fftfreq(n, 1/n)/2.5
    u = np.zeros(n, dtype=np.complex128)
    u[0] = 1
    u[2*L:3*L], u[8*L:9*L] = x/L, y/L
    if code in (0, 1, 2, 5, 6):
        v = -1.25*u
    else:
        v = (-1j*w-.25)*u
        v[0] = 0
    u[10*L] += sign*gain/32
    if code in (0, 1, 3, 5, 6):
        factor = h*h
    else:
        factor = response(w[10*L:12*L-1], h)
        assert np.min(np.abs(factor)) >= .70*h*a
        if code == 9:
            factor *= 1.01
    precision = {10: 24, 11: frac}.get(code, 0)
    results = []
    for steps in (32, 64):
        solution = propagate(u, v, w, t, steps)
        modes = project(solution, L, sign*gain/(1024*L), precision)
        modes[0] += sign*gain/16
        results.append(-L**2*(modes/factor).real)
    coarse, fine = results
    integers = np.floor(fine+.5).astype(int)
    delta = np.max(np.abs(fine-coarse))
    if precision:
        assert np.array_equal(np.floor(coarse+.5), integers)
        delta = 0.
    misses = np.count_nonzero(integers != target)
    error = np.max(np.abs(fine-target))
    gain_error = max(np.max(np.abs(fine/(1+r/(64*L))-target)) for r in (-1, 1))
    if code == -1:
        assert error < .45 and gain_error < .5 and misses == 0
        return delta, (L, kind, sign, frac, 17+6*(L.bit_length()-1), integers[0],
                       integers[L-1], integers[-1], misses, int(np.floor(1000*error+.5)),
                       int(np.floor(1000*gain_error+.5)))
    return delta, (L, code, integers[0], int(np.floor(1000*fine[L-1]+.5)), misses)


def run():
    tests, controls = [], []
    worst = 0.
    for n in (2, 8, 32, 128):
        for kind in range(4):
            for sign in (0, -1, 1):
                delta, row = experiment(n, kind, sign)
                tests.append(row)
                worst = max(worst, delta)
        for code, kind in enumerate((1, 1, 1, 1, 1, 4, 5, 4, 5, 1, 0, 0)):
            delta, row = experiment(n, kind, 0, code)
            controls.append(row)
            worst = max(worst, delta)
        print("length", n, "middle scores in thousandths", [int(r[3]) for r in controls[-12:]])
    print("largest smooth change", float(worst))
    assert worst < .0001
    return tests, controls


if __name__ == "__main__":
    tests, controls = run()
    main = "L pair sign frac old_frac first middle last miss error cal"
    extra = "L code first middle miss"
    for file, head, table in (("tests.csv", main, tests), ("controls.csv", extra, controls)):
        with (ROOT/file).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(head.split())
            writer.writerows(table)
        print(file, len(table))
