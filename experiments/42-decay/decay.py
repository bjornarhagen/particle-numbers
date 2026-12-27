"""Predict slow loss of the breathing motion from the first open harmonic."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import asin, cos, pi, sin
import os

import numpy as np

import emission
import profiles as p
import radial


KEY = "h width dt w"
THEORY = "n sigma k coefficient action flux slope"
RUN = KEY+" amplitude quadrant"
START = "q before corrected error removed"
WINDOW = "start stop rate size rate4 size4 lost"
PERIOD = 32000
END, STEP = 5*PERIOD, 10


def cases():
    for w in (.983, .986, .987, .988, .9893, .9895, .98955):
        for a in (.0004, .0008):
            for j in (0, 2):
                yield .25, 896, .1, w, a, j
    for w in (.986, .988, .9895, .98955):
        for j in (0, 2):
            yield .125, 896, .05, w, .0008, j
    for w in (.988, .9895):
        for j in (0, 2):
            yield .25, 1280, .1, w, .0008, j


def predict(h, width, dt, w):
    r, u, v, _ = p.at_frequency(w, h, width)
    a = r[1:-1]
    f = np.array([u, v])[:, 1:-1]
    n, _, sigma, k, mode, coef = emission.harmonics(a, f, w, dt)
    # The positive coefficient in 40 is half the cosine amplitude.
    x, y, z = 2*a*mode
    theta, phase = 2*asin(w*dt/2), sigma*dt
    action = 2*pi*h/dt*np.sum(sin(phase)*(x*x+cos(theta)*(y*y+z*z))
                              + 2*sin(theta)*cos(phase)*y*z)
    flux = 4*pi*sin(k*h)/h*abs(coef)**2
    slope = n*(n-1)*flux/action
    theory = (n, sigma, k, abs(coef), action, flux, slope)
    return (r, u, v, sigma, mode), theory


def peak(t, weight, values):
    signal = 2*weight*(values-weight@values)
    spacing = 2*pi/(len(t)*STEP)
    index = np.argmax(abs(np.fft.rfft(signal))[1:])+1
    lo, hi = (index-1)*spacing, (index+1)*spacing

    def height(rate):
        return abs(np.exp(-1j*rate*t)@signal)

    for _ in range(40):
        a, b = (2*lo+hi)/3, (lo+2*hi)/3
        if height(a) < height(b):
            lo = a
        else:
            hi = b
    rate = .5*(lo+hi)
    return rate, height(rate)


def series(t, center, shell, absorbed):
    for start in range(PERIOD, END, PERIOD):
        stop = start+PERIOD
        mask = (t >= start) & (t <= stop)
        tau = t[mask]-(start+stop)/2
        weight = np.cos(pi*tau/PERIOD)**8
        weight /= weight.sum()
        a = peak(tau, weight, center[mask])
        b = peak(tau, weight, shell[mask])
        yield start, stop, *a, *b, weight@absorbed[mask]


def trial(step, info, key):
    h, width, dt, w, scale, j = key
    r, u, v, sigma, mode = info
    cur, old, stats = emission.launch(r, u, v, dt, w, (sigma, mode), scale, j*pi/2)
    return monitor(step, key, r, cur, old, stats)


def monitor(step, key, r, cur, old, stats):
    h, width, dt = key[:3]
    gamma = .6*(np.maximum(r-352, 0)/(width-352))**6
    removed = np.zeros(1)
    t = np.arange(0, END+1, STEP)
    center, shell, absorbed = np.empty((3, len(t)))
    error = 0.
    for i, time in enumerate(t):
        if time:
            cur, old = radial.evolve(step, cur, old, h, dt, round(STEP/dt), gamma, removed)
        absorbed[i] = 4*pi*h*removed[0]
        if time % 500 == 0:
            q = 4*pi*h*(old[1]@cur[2]-old[2]@cur[1])/dt
            error = max(error, abs(q+absorbed[i]-stats[0]))
        center[i] = np.linalg.norm(4*cur[1:, 1]-.5*cur[1:, 2])/(3*h)
        shell[i] = np.linalg.norm(cur[1:, round(4/h)])/4
    assert np.isfinite(center).all() and error < 1e-7
    rows = [(*key, *row) for row in series(t, center, shell, absorbed)]
    print(key, rows[0][-4], rows[-1][-4], flush=True)
    return (*key, *stats, error, absorbed[-1]), rows


def main():
    step = radial.compile_radial()
    radial.controls(step)
    prepared = {}
    with (p.HERE/"predictions.csv").open("w", newline="") as a:
        writer = csv.writer(a, lineterminator="\n")
        writer.writerow((KEY+" "+THEORY).split())
        for key in dict.fromkeys(case[:4] for case in cases()):
            prepared[key], theory = predict(*key)
            writer.writerow((*key, *theory))
    with (p.HERE/"trials.csv").open("w", newline="") as b, \
         (p.HERE/"windows.csv").open("w", newline="") as c:
        summary, readings = [csv.writer(file, lineterminator="\n") for file in (b, c)]
        summary.writerow((RUN+" "+START).split())
        readings.writerow((RUN+" "+WINDOW).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            def run(key):
                return trial(step, prepared[key[:4]], key)
            for row, samples in pool.map(run, cases()):
                summary.writerow(row)
                readings.writerows(samples)
                b.flush()
                c.flush()


if __name__ == "__main__":
    main()
