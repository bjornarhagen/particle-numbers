"""492. Raw wave evolution and time-mesh extrema. Write the two study tables."""
import csv
from pathlib import Path
import subprocess
import sys
from typing import NamedTuple

import numpy as np


HERE = Path(__file__).resolve().parent
MARK = np.exp(-2.5 * np.pi)
HEADER = ("n,l,ppm,j,high,call,joined,first,last,tstop,stop,gap,swing,"
          "low0,low12,low16,space,time,peaks,times")


def menu(n):
    return [(n, 0, 0)] + [
        (n, ell, signed * ppm)
        for ell, ppm in [(1, 600000), (3, 100000)]
        + [(n, size) for size in (100, 30, 10, 3, 1, .1)]
        for signed in (1, -1)
    ]


def smooth(ell, ppm):
    v = ell / 2.5
    d = abs(ppm) * 1e-6 * v
    return max(d, np.hypot(d*d, v*d),
               np.hypot(3*v*d*d, v*v*d+d**3),
               np.hypot(d**4+4*v*v*d*d, v**3*d+6*v*d**3))


def solve(cases, length, rate):
    """One RK4 trajectory per launch, including the signed partners."""
    n, ell, ppm = np.array(cases).T[:, :, None]
    scale = np.where(n == ell, n, 1)
    theta = 2*np.pi*np.arange(length) / length / scale
    field = np.exp(1j*(n*theta + (ppm/1e6)*np.sin(ell*theta)))
    velocity = -1.25 * field
    modes = scale*np.fft.fftfreq(length, 1/length)
    multiplier = -(modes/2.5)**2
    step = 1/rate
    records = np.empty((19*rate+2, len(cases), 12))
    band = []

    def accel(u, v):
        lap = np.fft.ifft(multiplier * np.fft.fft(u))
        return lap + (1 - np.abs(u)**2)*u - .5*v

    for i in range(len(records)):
        records[i] = np.abs(field[:, ::length//12])**2
        if i in (0, 12*rate, 16*rate):
            coeff = np.fft.fft(field)/length
            band.append(np.linalg.norm(coeff*(np.abs(modes) <= 2.0001), axis=1))
        if i+1 == len(records):
            break
        a = accel(field, velocity)
        v2 = velocity + (.5*step)*a
        b = accel(field + (.5*step)*velocity, v2)
        v3 = velocity + (.5*step)*b
        c = accel(field + (.5*step)*v2, v3)
        v4 = velocity + step*c
        d = accel(field + step*v3, v4)
        field += (step/6) * (velocity + 2*v2 + 2*v3 + v4)
        velocity += (step/6) * (a + 2*b + 2*c + d)

    if not np.isfinite(records).all():
        raise ArithmeticError("non-finite brightness")
    symmetry = 0.
    for i, (turns, kind, amplitude) in enumerate(cases):
        if amplitude > 0:
            if cases[i+1] != (turns, kind, -amplitude):
                raise ValueError("sign pairing")
            partner = np.roll(records[:, i], -2 if kind == 3 else -6, axis=-1)
            symmetry = max(symmetry, np.max(abs(partner - records[:, i+1])))
    return records, np.column_stack(band), symmetry


class Prefix(NamedTuple):
    high: int
    done: bool
    joins: tuple
    values: np.ndarray
    times: np.ndarray


def trace(signal, rate):
    slope = np.diff(signal)
    trough = (slope[:-1] <= 0) & (slope[1:] > 0)
    crest = (slope[:-1] >= 0) & (slope[1:] < 0)
    index = 1 + np.flatnonzero(trough | crest)
    if not np.all(trough[index[::2]-1]) or not np.all(crest[index[1::2]-1]):
        raise ArithmeticError("extrema out of order")
    left, right = slope[index-1], slope[index]
    offset = .5*(left+right)/(left-right)
    times = (index + offset)/rate
    values = np.maximum(0., signal[index] + .25*offset*(left+right))
    complete = np.count_nonzero(times <= 19)//2
    if not complete:
        raise ArithmeticError("missing first swing")
    low = np.flatnonzero(values[1:2*complete:2] <= MARK)
    done = bool(low.size)
    high = int(low[0]) if done else complete
    end = 2*(high+done)
    joins = tuple(np.flatnonzero(values[2:2*high:2] > MARK))
    return Prefix(high, done, joins, values[:end], times[:end])


def measurements(row, coarse, spatial):
    high, done, joins, values, times = row
    gap = min(np.min(abs(values[1::2]-MARK)),
              np.min(abs(values[2:2*high:2]-MARK), initial=np.inf))
    change = np.min(abs(np.diff(values, prepend=1.)))
    if coarse[:3] == spatial[:3] == row[:3]:
        dy = max(np.max(abs(other.values - values)) for other in (coarse, spatial))
        dt = max(np.max(abs(other.times - times)) for other in (coarse, spatial))
    else:
        dy = dt = -1.
    estimates = (high, (high+1)//2 if done else -1, len(joins),
                 values[0], values[2*high-1] if high else -1.,
                 times[-1] if done else -1., values[-1] if done else -1.,
                 gap, change)
    return estimates, dy, dt


def batch(cases, size, results):
    coarse, _, sym1 = solve(cases, size, 256)
    spatial, _, sym2 = solve(cases, 2*size, 256)
    fine, low, sym3 = solve(cases, 2*size, 512)
    for q, key in enumerate(cases):
        for j in range(12):
            a, b, c = coarse[:, q, j], spatial[:, q, j], fine[:, q, j]
            ds = np.max(abs(a[:-1] - b[:-1]))
            dt = np.max(abs(b[:-1] - c[::2]))
            est, ep, et = measurements(trace(c, 512), trace(a, 256), trace(b, 256))
            results[key, j] = (*est, *low[q], ds, dt, ep, et)
    return max(sym1, sym2, sym3)


def write():
    cases = [item for n in (5, 6, 7, 8, 10, 12) for item in menu(n)]
    for n, ell, ppm in cases:
        limit = {0: .25, 1: .241, 3: .236}.get(ell, .054)
        if smooth(ell, ppm) >= limit:
            raise ValueError("launch outside derivative budget")
    results = {}
    defects = [batch([c for c in cases if c[1] < 5], 96, results)]
    for counts in ((5, 6, 7), (8, 10, 12)):
        defects.append(batch([c for c in cases if c[1] in counts], 24, results))
    with (HERE / "tests.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(HEADER.split(","))
        for key in cases:
            for j in range(12):
                values = results[key, j]
                writer.writerow([*key, j, *values[:3],
                                 *(format(x, ".12g") for x in values[3:])])
    print(f"A: {len(results)} traces. Maximum sign defect {max(defects):.5g}. "
          f"Sign prediction {'pass' if max(defects) <= 1e-5 else 'miss'}.", flush=True)


if __name__ == "__main__":
    write()
    subprocess.run([sys.executable, "-B", str(HERE / "check.py"), "--write"], check=True)
