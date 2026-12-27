"""Duhamel integrals on each fast lap, with Gauss nodes in physical coordinates."""

import csv
from math import log, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
GAMMA = sqrt(6)/4


def grid(size):
    x, w = np.polynomial.legendre.leggauss(size)
    p = np.polynomial.legendre.legvander(x, size)
    integral = np.column_stack((1+x, p[:, 2:]-p[:, :-2]))/2
    weights = np.pi*(integral@p[:, :-1].T)*w
    assert np.max(abs(weights.sum(axis=1)-np.pi*(1+x))) < 1e-12
    t = np.pi*(1+x)
    return t, np.pi*w, weights


def components(q, p):
    position = [q.mean(axis=0), (q[0]-q[1])/2, (q[0]+q[1]-2*q[2])/6]
    velocity = [p.mean(axis=0)/2, (p[0]-p[1])/2, (p[0]+p[1]-2*p[2])/6]
    return np.array(position)-1j*np.array(velocity)


def energy(q, p, a):
    u = q*(2+a*q)
    return .5*(p*p).sum(axis=0)+.125*((u*u).sum(axis=0)+u.sum(axis=0)**2)


def solve(size, cases):
    n, mu, nu = np.array(cases).T
    a = 1/(4*np.pi*n)
    q = np.array([[1.], [-1.], [0.]])+a*mu/32
    p = np.array([[1.], [1.], [-2.]])*a*nu/32
    start = energy(q, p, a)
    t, w, mat = grid(size)
    sin1, sin2 = np.sin(t), np.sin(2*t)/2
    cos1, cos2 = np.cos(t), np.cos(2*t)
    lag = t[:, None]-t
    edge = mat*np.sin(lag)
    mean = mat*np.sin(2*lag)/2-edge
    position = -w*sin1
    velocity = w*cos1
    dm, dp = -w*sin2-position, w*cos2-velocity
    phase = np.column_stack((cos1, sin1, cos2-cos1, sin2-sin1))
    history = np.zeros((72*max(n)+1, 3, len(cases)), dtype=complex)
    worst = 0.

    for lap in range(1, len(history)):
        qm, pm = q.mean(axis=0), p.mean(axis=0)
        base = phase[:, :2]@np.array([q.ravel(), p.ravel()])
        base = base.reshape(size, 3, -1)+(phase[:, 2:]@np.array([qm, pm]))[:, None, :]
        y = base
        for _ in range(40):
            square = y*y
            force = -a*(y*(y+y.sum(axis=1, keepdims=True))
                        +.5*(1+a*y)*(square+square.sum(axis=1, keepdims=True)))
            full = force.reshape(size, -1)
            avg = force.mean(axis=1)
            updated = base+(edge@full).reshape(y.shape)+(mean@avg)[:, None, :]
            if np.max(abs(updated-y)) < 1e-13:
                break
            y = updated
        else:
            raise AssertionError(("iteration", size, lap))
        active = lap <= 72*n
        q += active*((position@full).reshape(q.shape)+dm@avg)
        p += active*((velocity@full).reshape(p.shape)+dp@avg)
        history[lap] = components(q, p)
        worst = max(worst, float(np.max(abs(energy(q, p, a)/start-1))))
    assert worst < 1e-8, worst
    print("grid", size, "relative drift", worst, flush=True)
    return history


def readings(cases, history):
    for case, (n, mu, nu) in enumerate(cases):
        data = history[n:72*n+1, :, case]
        time = np.arange(n, 72*n+1)/(2*n)
        z, w, p = data.imag.T

        def crossing(signal):
            hits = np.flatnonzero(signal <= 0)
            if len(hits) == 0:
                return -1.
            j = hits[0]
            if j == 0:
                return .5
            return time[j-1]+signal[j-1]/(2*n*(signal[j-1]-signal[j]))

        center = crossing(z)
        receiver = crossing(z-p)
        ws = np.interp(center, time, w) if center >= 0 else 0.
        ps = np.interp(center, time, p) if center >= 0 else 0.
        a = 1/(4*np.pi*n)
        c, d = GAMMA*(mu+5)/32, -nu/64
        r = sqrt(c*c+3*d*d)
        target = gap = -1.
        if r:
            target = log(2/(a*r))/GAMMA
            assert .5 < target < 36
            expected = [0., 1j*c/r, 1j*d/r]
            gap = max(abs(np.interp(target, time, y)-goal)
                      for y, goal in zip(data.T, expected, strict=True))
        yield target, center, receiver, ws, ps, gap


def write(file, cases, data):
    with (ROOT/file).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("N mu32 nu32 prediction mean receiver W P error".split())
        for key, row in zip(cases, data, strict=True):
            writer.writerow((*key, *(round(x*1e8) for x in row)))
    print(file, len(data), data[-3:])


if __name__ == "__main__":
    counts = [4, 8, 16, 32, 64]
    cases = [(n, u, 0) for n in counts for u in (-10, 0, 5)]
    cases += [(n, -5, v) for n in counts for v in (-1, 0, 1)]
    low, high = [np.array(list(readings(cases, solve(size, cases)))) for size in (36, 44)]
    gap = np.max(abs(low-high))
    print("refinement", gap)
    assert gap < 1e-5
    write("tests.csv", cases[:15], high[:15])
    write("controls.csv", cases[15:], high[15:])
