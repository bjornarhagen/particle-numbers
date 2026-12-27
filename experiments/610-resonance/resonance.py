"""Reciprocal triangle at fixed slow time, by extrapolated midpoint steps."""

import csv
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def advance(force, y, h):
    # Smoothed modified midpoint with polynomial extrapolation in step^2.
    prev = []
    first = force(y)
    for count in range(2, 13, 2):
        step = h/count
        x, z = y, y+step*first
        for _ in range(count-1):
            x, z = z, x+2*step*force(z)
        row = [.5*(x+z+step*force(z))]
        for k, lower in enumerate(prev):
            ratio = (count/(count-2*k-2))**2
            row.append(row[-1]+(row[-1]-lower)/(ratio-1))
        prev = row
    return prev[-1]


def evolve(force, initial, time, steps, energy):
    value = initial
    baseline = energy(value)
    worst = 0.
    for _ in range(steps):
        value = advance(force, value, time/steps)
        drift = np.abs(energy(value)-baseline)/np.maximum(1., np.abs(baseline))
        worst = max(worst, float(np.max(drift)))
    assert np.isfinite(value).all() and worst < 1e-6, worst
    return value, worst


def solve(cases, rate):
    n, s, t, laps, d, h = np.asarray(cases, float).T
    a = 1/(4*np.pi*n)
    k = -.5+d*a
    duration = 2*np.pi*n*laps+h
    slow = duration*a

    def weight(u):
        return (1+k)*u-k*u.sum(axis=0)

    def force(y):
        q, p = y[:3], y[3:]
        return np.concatenate((p, -(1+a*q)*weight((2+a*q)*q)))

    def energy(y):
        q, p = y[:3], y[3:]
        u = (2+a*q)*q
        return (.5*p*p+.25*u*weight(u)).sum(axis=0)

    def averaged(y):
        z, w = y[0], y[1:]
        out = np.empty_like(y)
        out[0] = .125j*(w*w).sum(axis=0)-1j*d*z
        out[1:] = 1.5j*z*w.conj()+1j*d*w
        return out

    def invariant(y):
        return 4*abs(y[0])**2+(abs(y[1:])**2).mean(axis=0)

    start = np.zeros((6, len(n)))
    start[0], start[1] = s, t
    y, drift = evolve(force, start, duration, rate*128, energy)
    mean = start[:3].mean(axis=0)
    initial = np.vstack([mean, start[:3]-mean]).astype(complex)
    avg, error = evolve(averaged, initial, slow, rate*16, invariant)
    print("rate", rate, "relative drifts", drift, error, flush=True)
    opposite = (s != t) & (d == 0)
    phase = np.sqrt(6)*slow[opposite]/4
    assert np.max(abs(avg[0, opposite]-1j*np.tanh(phase)/np.sqrt(6))) < 1e-6
    assert np.max(abs(avg[1:, opposite]-initial[1:, opposite]/np.cosh(phase))) < 1e-6
    q, p = y[:3], y[3:]
    qm, pm = q.mean(axis=0), p.mean(axis=0)
    e = np.exp(1j*h)
    actual = np.vstack([(qm-.5j*pm)/(e*e), (q-qm-1j*(p-pm))/e])
    speed = -np.imag(2*avg[0]*e*e+avg[3]*e)
    return np.array([p[2], speed, abs(actual-avg).max(axis=0),
                     s*t*(1+a*q[2])*p[2], s*t*speed]).T


def cases():
    for n, s, t in product((1, 2, 4, 8, 16, 32), (-1, 1), (-1, 1)):
        for laps in (1, 2, 4, 6, 8, 12, 16, 20, 24, 28, 32):
            if n == 4 or laps <= 4:
                yield n, s, t, laps, 0, 0
    for n, s, t, d, h in product((4, 16), (-1, 1), (-1, 1),
                                 (-32, -1, 0, 1, 32), (-8, -1, 0, 1, 8)):
        yield n, s, t, 1, d/128, h/64


def save(file, headers, keys, data):
    with (ROOT/file).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow((headers+" speed average distance margin predicted").split())
        for key, row in zip(keys, data, strict=True):
            out.writerow((*key, *(round(x*1e9) for x in row)))
    print(file, len(data), "failures full, average", (data[:, 3:] <= 0).sum(axis=0))


if __name__ == "__main__":
    all_cases = list(cases())
    assert len(all_cases) == 304
    low, high = [solve(all_cases, rate) for rate in (24, 32)]
    ratio = float(np.max(abs(low-high)/np.maximum(1, abs(high))))
    print("refinement", ratio)
    assert ratio < 1e-6
    tests = [row[:4] for row in all_cases[:104]]
    controls = [(n, s, t, int(128*d), int(64*h))
                for n, s, t, _, d, h in all_cases[104:]]
    save("tests.csv", "N s t b", tests, high[:104])
    save("controls.csv", "N s t D H", controls, high[104:])
