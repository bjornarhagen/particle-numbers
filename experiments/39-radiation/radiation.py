"""Measure upper harmonics and traveling waves from radial breathing."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import asin, pi, sin, sqrt
import os

import numpy as np

import profiles as p
import radial
import spectrum


BASE = (.25, 640, .1)
GRIDS = (BASE, (.25, 896, .1), (.125, 640, .05))
FREQUENCIES = (.988, .9895, .98985)
KEY = "h width dt w kick"
FIELDS = "q error gap predicted carrier breathing amplitude threshold"
LINES = "n frequency distance k center far near outer outward inward residual lower higher"
SENSORS = np.arange(160, 321, 2)
START, END, STRIDE = 10000, 50000, 5


def cases():
    selector = os.environ.get("RADIATION_GRID", "all")
    if selector not in ("all", "main", "checks"):
        raise ValueError("Choose all, main or checks")
    for grid in GRIDS:
        if selector != "all" and (grid == BASE) != (selector == "main"):
            continue
        for w in FREQUENCIES:
            for kick in ((.0016, .0008, .0032, .0004) if grid == BASE else (.0016, .0008)):
                yield (*grid, w, kick)


def observe(t, center, field, h, dt, predicted, carrier):
    # Fit the envelope within a neighborhood of the linear prediction.
    tau = t-t.mean()
    weight = np.sin(pi*(t-t[0])/(t[-1]-t[0]))**8
    weight /= weight.sum()
    envelope = abs(center)
    amplitude = weight*(envelope-weight@envelope)

    def strength(rate):
        return abs(np.exp(-1j*rate*tau)@amplitude)

    lo, hi = .93*predicted, 1.07*predicted
    for _ in range(32):
        a, b = (2*lo+hi)/3, (lo+2*hi)/3
        if strength(a) < strength(b):
            lo = a
        else:
            hi = b
    breathing = .5*(lo+hi)

    def line(frequency):
        window = weight*np.exp(-1j*frequency*tau)
        return window@center, window@field

    def rms(x):
        return sqrt(np.mean(abs(x)**2))

    rows = []
    threshold = 2*asin(dt/2)/dt
    for n in range(1, 7):
        frequency = carrier+n*breathing
        near_center, wave = line(frequency)
        left, right = [rms(line(frequency+offset*breathing)[1]) for offset in (-.4, .4)]
        k = outward = inward = residual = None
        if frequency > threshold:
            k = 2*asin(.5*h*sqrt((2*sin(.5*dt*frequency)/dt)**2-1))/h
            pair = np.exp(1j*np.outer(SENSORS, [-k, k]))
            fit = np.linalg.lstsq(pair, wave, rcond=None)[0]
            outward, inward = abs(fit)
            residual = rms(wave-pair@fit)/rms(wave)
        rows.append((n, frequency, frequency-threshold, k, abs(near_center), rms(wave),
                     rms(wave[:20]), rms(wave[-20:]), outward, inward, residual, left, right))
    return carrier, breathing, 2*strength(breathing), threshold, rows


def trial(step, case):
    h, width, dt, w, kick = case
    r, u, v, w = p.at_frequency(w, h, width)
    f = np.array([u[1:-1], v[1:-1]])
    omega = w*sqrt(1-(w*dt/2)**2)
    q = p.charge(r[1:-1], f, w)*omega/w
    gap, _, predicted, _ = spectrum.frequency(r[1:-1], f, w, dt)
    cur, old, _ = radial.start((r, u, v, w, omega), dt, kick)
    removed = np.zeros(1)
    gamma = .6*(np.maximum(r-352, 0)/(width-352))**4
    probes = np.rint(SENSORS/h).astype(int)
    assert np.array_equal(r[probes], SENSORS)
    assert STRIDE/dt == round(STRIDE/dt)
    values, fields = [], []
    error = 0.
    for time in range(0, END+1, STRIDE):
        if time:
            cur, old = radial.evolve(step, cur, old, h, dt, round(STRIDE/dt), gamma, removed)
        if time % 500 == 0:
            charge = 4*pi*h*((old[1]@cur[2]-old[2]@cur[1])/dt+removed[0])
            error = max(error, abs(charge-q))
        if time >= START:
            x, y = (4*cur[1:, 1]-.5*cur[1:, 2])/(3*h)
            values.append(complex(x, y))
            fields.append(cur[1, probes]+1j*cur[2, probes])
    assert error < 1e-7 and np.isfinite(fields).all()
    # Sampling every five time units aliases a carrier near 1. Remove the
    # known background rotation first and fit its remaining slow drift.
    t = np.arange(START, END+1, STRIDE)
    background = 2*asin(w*dt/2)/dt
    center = np.asarray(values)
    phase = np.unwrap(np.angle(center*np.exp(-1j*background*t)))
    # Remove the common carrier to estimate the correction, then restore it
    # for the laboratory-frame frequency and the discrete dispersion law.
    tau = t-t.mean()
    weight = np.sin(pi*(t-t[0])/(t[-1]-t[0]))**8
    drift = (weight*tau)@phase/((weight*tau)@tau)
    carrier, breathing, amplitude, threshold, rows = observe(
        t, center, np.asarray(fields), h, dt, predicted, background+drift)
    print(case, "ratio", round((threshold-carrier)/breathing, 4),
          "far", [f"{row[5]:.2g}" for row in rows], flush=True)
    return ((*case, q, error, gap, predicted, carrier, breathing, amplitude, threshold),
            [(*case, *row) for row in rows])


def main():
    step = radial.compile_radial()
    radial.controls(step)
    with (p.HERE/"trials.csv").open("w", newline="") as a, \
         (p.HERE/"lines.csv").open("w", newline="") as b:
        writers = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        for writer, fields in zip(writers, (FIELDS, LINES)):
            writer.writerow((KEY+" "+fields).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for row, lines in pool.map(lambda case: trial(step, case), cases()):
                for writer, file, batch in zip(writers, (a, b), ([row], lines)):
                    for record in batch:
                        writer.writerow(None if x is None else f"{x:.14g}" for x in record)
                    file.flush()


if __name__ == "__main__":
    main()
