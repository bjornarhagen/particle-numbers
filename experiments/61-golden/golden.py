"""Measure the phase between amplitude peaks without a target angle. Run python run.py 61."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import asin, pi, sqrt
import os

import numpy as np

import profiles
import radial
import spectrum


HERE = profiles.HERE
KEY = "id h dt radius w push second end"
TRIAL = (KEY+" q carrier sigma launch before after remaining absorbed q12 error "
         "minimum minstep maxstep alias swing dense short sparse")
SERIES = "id time real imag"
PEAKS = "id stride window tick time magnitude turns dip"
PROBES = ((2, 80), (2, 48), (8, 80))
NUDGE_TIME = 42000


def cases():
    for h in (.25, .125):
        for w in (.982, .983, .984, .985, .986):
            yield h, .4*h, 448, w, .0002, 0., 110000
    for w in (.983, .985):
        for push, extra, radius in ((-.0002, 0., 448), (.0008, 0., 448),
                                    (.0002, 0., 704), (.0002, .01, 448)):
            yield .25, .1, radius, w, push, extra, 110000
    yield .25, .1, 448, .984, 0., 0., 20000


def preparation(key):
    h, dt, width, w = key
    r, u, v, w = profiles.at_frequency(w, h, width)
    fields = np.array([u[1:-1], v[1:-1]])
    omega = w*sqrt(1-(w*dt/2)**2)
    q = profiles.charge(r[1:-1], fields, w)*omega/w
    gap, _, sigma, _ = spectrum.frequency(r[1:-1], fields, w, dt)
    assert 0 < sigma < gap
    damping = .6*(np.maximum(r-240, 0)/(width-240))**4
    return (r, u, v, w, omega), q, 2*asin(w*dt/2)/dt, sigma, damping


def rotate(layers, r, strength):
    factor = np.exp(1j*strength*r*r/(100+r*r))
    for layer in layers:
        rotated = factor*(layer[1]+1j*layer[2])
        layer[1], layer[2] = rotated.real, rotated.imag


def peaks(magnitude, phase, stride, window):
    """Peak times use only the magnitude. Measure the phase at each refined time."""
    half = window//stride
    kernel = np.hanning(2*half+1)
    smoothed = np.convolve(magnitude, kernel/kernel.sum(), mode="valid")
    above = (smoothed[1:-1] > smoothed[:-2]) & (smoothed[1:-1] >= smoothed[2:])
    indices = np.flatnonzero(above)+1
    previous = None
    for j in indices:
        y0, y, y1 = smoothed[j-1:j+2]
        shift = .5*(y0-y1)/((y0-y)+(y1-y))
        height = y+.25*(y1-y0)*shift
        tick = j+half
        t = (tick+shift)*stride
        direction = -1 if shift < 0 else 1
        angle = phase[tick]+abs(shift)*(phase[tick+direction]-phase[tick])
        dip = None
        if previous is not None:
            k, last = previous
            dip = min(last, height)-smoothed[k:j+1].min()
        yield stride, window, tick, t, height, angle/(2*pi), dip
        previous = j, height


def trial(step, key, data):
    index, h, dt, width, w, push, second, end = key
    state, q, carrier, sigma, damping = data
    r = state[0]
    cur, old, _ = radial.start(state, dt, push)
    sink = np.zeros(1)
    stride = round(2/dt)
    center = np.empty(end//2+1, complex)
    error, before, after = 0., None, None

    def charge():
        return (4*pi*h/dt)*(old[1]*cur[2]-old[2]*cur[1])

    launch = charge().sum()
    for j in range(len(center)):
        if j:
            cur, old = radial.evolve(step, cur, old, h, dt, stride, damping, sink)
        if second and 2*j == NUDGE_TIME:
            before = charge().sum()
            rotate((cur, old), r, second)
            after = charge().sum()
        if j % 50 == 0:
            error = max(error, abs(charge().sum()+4*pi*h*sink[0]-q))
        center[j] = complex(4*cur[1, 1]-.5*cur[1, 2], 4*cur[2, 1]-.5*cur[2, 2])/(3*h)

    density = charge()
    a = round(12/h)
    q12 = density[:a].sum()+.5*density[a]
    assert np.isfinite(center).all() and error < 1e-7*q
    phase = np.unwrap(np.angle(center))
    increments = np.diff(phase)
    times = np.arange(0, end+1, 8)
    sparse = center[::4]
    alternate = times+np.unwrap(np.angle(sparse*np.exp(-1j*times)))
    alias = abs(alternate-phase[::4]).max()
    stats, counts = [], []
    for sample, window in PROBES:
        series = (abs(center), phase) if sample == 2 else (abs(sparse), alternate)
        readings = list(peaks(*series, sample, window))
        stats.extend((index, *p) for p in readings)
        counts.append(len(readings))
    record = (*key, q, carrier, sigma, launch, before, after, density.sum(), 4*pi*h*sink[0],
              q12, error, abs(center).min(), increments.min(), increments.max(),
              alias, np.ptp(abs(center)), *counts)
    print("Measured", key, "peak counts", counts, flush=True)
    return record, sparse, stats


def main():
    step = radial.compile_radial()
    radial.controls(step)
    keys = [(j, *case) for j, case in enumerate(cases())]
    # Compute all linear forecasts before any trajectory.
    lookup = {k: preparation(k) for k in dict.fromkeys(row[1:5] for row in keys)}
    with (HERE/"trials.csv").open("w", newline="") as a, \
         (HERE/"series.csv").open("w", newline="") as b, \
         (HERE/"peaks.csv").open("w", newline="") as c:
        trials, series, events = (csv.writer(f, lineterminator="\n") for f in (a, b, c))
        for writer, fields in zip((trials, series, events), (TRIAL, SERIES, PEAKS)):
            writer.writerow(fields.split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for row, values, stats in pool.map(lambda key: trial(step, key, lookup[key[1:5]]), keys):
                trials.writerow(row)
                series.writerows((row[0], 8*i, z.real, z.imag) for i, z in enumerate(values))
                events.writerows(stats)
                for f in (a, b, c):
                    f.flush()


if __name__ == "__main__":
    main()
