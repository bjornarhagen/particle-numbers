"""Reconstruct the ring with staggered velocities and count ray crossings."""
from collections import defaultdict
import csv
from itertools import product
from math import isfinite, pi
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
GRIDS = (480, 960)
PAIRS = ((2, 3), (3, 2), (2, 5), (2, 4))
PHASES = (0., pi/5)
AMPS = (.025, .05, .1)
TIMES = (0, 2, 5, 15, 60, 75)


def read(name, labels):
    with (HERE/name).open() as file:
        rows = csv.reader(file)
        assert next(rows) == ("m n sites dt amplitude delta kind time "+labels).split()
        for m, n, size, dt, amp, angle, kind, t, *fields in rows:
            key = int(m), int(n), int(size), float(amp), float(angle), kind
            assert float(dt) == 60/int(size)
            values = tuple(map(float, fields))
            assert len(values) == 3 and all(map(isfinite, values))
            yield key, float(t), values


def count(u):
    v = np.roll(u, -1, axis=1)
    inner, cross = (u.conj()*v).real, (u.conj()*v).imag
    # Count oriented crossings of the positive real axis. Include just
    # one endpoint in the test to handle a vertex exactly on the ray.
    above = u.imag > 0
    up = ~above & (v.imag > 0) & (cross > 0)
    down = above & (v.imag <= 0) & (cross < 0)
    winding = up.sum(axis=1)-down.sum(axis=1)
    # Distance to a chord is its triangle height when the foot lies inside.
    a, b = abs(u), abs(v)
    internal = inner < np.minimum(a*a, b*b)
    height = abs(cross)/np.maximum(abs(v-u), 1e-100)
    minimum = np.min(np.where(internal, height, a), axis=1)
    jump = np.arctan2(abs(cross), inner).max(axis=1)
    assert minimum.min() > 1e-6 and jump.max() < pi/2
    return np.column_stack((minimum, jump, winding))


def replay(size, history, terms):
    keys = [k for k in history if k[2] == size]
    tstep = 60/size
    angle = 2*pi*np.arange(size)/size
    u = np.array([a*(np.exp(1j*m*angle)+(0 if kind == "pure" else
                  .5*np.exp(1j*(n*angle+phase)))) for m, n, _, a, phase, kind in keys])
    nonlinear = np.array([key[-1] != "linear" for key in keys])[:, None]
    recorded = np.array([history[k] for k in keys])
    modes = {k: np.exp(-1j*k*angle)/size for k in range(-1, 11)}
    for j in range(round(75/tstep)+1):
        t = j*tstep
        assert np.all(recorded[:, j, 0] == t)
        stats = count(u)
        assert np.allclose(stats, recorded[:, j, 1:], rtol=1e-9, atol=1e-10)
        assert np.array_equal(stats[:, 2], [k[0] for k in keys])
        if t in TIMES:
            for key, field in zip(keys, u, strict=True):
                m, n = key[:2]
                expected = {m} if m == n else {m, n, 2*m-n, 2*n-m, m+n, m*n}
                row = terms[key, t]
                assert row.keys() == expected
                for k, value in row.items():
                    tolerance = 1e-14 if t == 2 else 1e-10*max(1., abs(field).max())
                    assert abs(value-modes[k]@field) < tolerance
        force = ((np.roll(u, -1, axis=1)+np.roll(u, 1, axis=1)-2*u)*(size/(48*pi))**2
                 + u*(1-nonlinear*abs(u)**2))
        if j == 0:
            vel = .75j*(1-tstep/2)*u+(tstep/2)*force
        else:
            vel = ((1-tstep/2)*vel+tstep*force)/(1+tstep/2)
        u += tstep*vel
    assert recorded.shape == (30, round(75/tstep)+1, 4)


def mixing(terms):
    slopes = defaultdict(list)
    for (m, n), size in product(PAIRS, GRIDS):
        linear = terms[(m, n, size, .1, 0., "linear"), 2]
        for k in linear.keys()-{m, n}:
            assert abs(linear[k]) < 1e-12
            values = np.array([[terms[(m, n, size, a, delta, "pair"), 2][k]
                                for a in AMPS] for delta in PHASES])
            j, remainder = divmod(k-m, n-m)
            if remainder:
                assert abs(values).max() < 1e-12
                continue
            assert abs(values).min() > 1e-14
            fit = np.polyfit(np.log(AMPS), np.log(abs(values)).T, 1)[0]
            assert np.max(abs(fit-abs(2*j-1))) < .25
            assert np.max(abs(values[1]/values[0]-np.exp(1j*j*pi/5))) < .01
            slopes[m, n, k].extend(fit)
    return slopes


def check():
    history, terms = defaultdict(list), defaultdict(dict)
    for key, t, row in read("history.csv", "minimum jump turns"):
        history[key].append((t, *row))
    for key, t, (k, real, imag) in read("terms.csv", "k real imag"):
        assert k.is_integer() and k not in terms[key, t]
        terms[key, t][int(k)] = complex(real, imag)
    expected = {(*pair, size, a, phase, "pair")
                for pair, size, a, phase in product(PAIRS, GRIDS, AMPS, PHASES)}
    expected.update((*pair, size, .1, 0., "linear") for pair, size in product(PAIRS, GRIDS))
    expected.update((k, k, size, .1, 0., "pure") for k, size in product((5, 6), GRIDS))
    assert history.keys() == expected and terms.keys() == set(product(expected, TIMES))
    for size in GRIDS:
        replay(size, history, terms)
    slopes = mixing(terms)
    print(f"58   Checked all {len(expected)} ring histories. Sixth-mode powers "
          f"{np.mean(slopes[2,3,6]):.3f} with (2,3), {np.mean(slopes[2,4,6]):.3f} with (2,4)")


if __name__ == "__main__":
    check()
