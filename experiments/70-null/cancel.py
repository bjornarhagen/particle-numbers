"""Measure the residual after timing a pulse train from a single push."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import pi, sqrt
import os

import numpy as np

import drive
import radial


HERE = drive.HERE
REF = .00001
GRIDS = [(.988, .25, .1, 320), (.988, .125, .05, 320), (.988, .25, .1, 512),
         (.986, .25, .1, 320), (.986, .125, .05, 320)]
FIELDS = ("id w h dt radius count push schedule q0 final absorbed balance sigma rate "
          "period re im full early early_sine early_trace late late_sine late_trace")


def calibration(signal):
    values = signal[1000:4600]
    time = 10*np.arange(1000, 4600)
    bins = 32768
    freq = 2*pi*np.fft.rfftfreq(bins, 10)
    transform = np.fft.rfft((values-values.mean())*np.hanning(len(values)), n=bins)
    select = np.flatnonzero((freq >= .005) & (freq <= .025))
    peak = select[np.argmax(abs(transform[select]))]

    def evaluate(rate):
        phase = time*rate
        x = np.column_stack((np.ones(len(time)), np.cos(phase), -np.sin(phase)))
        beta, residual, _, _ = np.linalg.lstsq(x, values-values.mean(), rcond=None)
        return residual[0], complex(beta[1], beta[2])

    lo, hi = freq[peak-1], freq[peak+1]
    for _ in range(55):
        a, b = (2*lo+hi)/3, (lo+2*hi)/3
        if evaluate(a)[0] < evaluate(b)[0]:
            hi = b
        else:
            lo = a
    rate = (lo+hi)/2
    return rate, evaluate(rate)[1]


def timing(grid, kind, clocks):
    w, _, dt, _ = grid
    n = 32 if w == .988 else 24
    target = (1+1/n)*(2*pi/clocks[grid][0])
    if kind == "fixed":
        delay = 811. if w == .988 else round((1+1/n)*2*pi/clocks[w, .25, .1, 320][0], 1)
        return np.arange(n)*round(delay/dt)
    if kind == "delay":
        return np.arange(n)*round(target/dt)
    assert kind == "clock"
    return np.rint(np.arange(n)*target/dt).astype(int)


def interpolate(y, time):
    """Lagrange interpolation through the four samples surrounding time."""
    i = np.floor(time/10).astype(int)
    z = time/10-i
    assert i.min() > 0 and i.max()+2 < len(y)
    return (-z*(z-1)*(z-2)*y[i-1]/6 + (z+1)*(z-1)*(z-2)*y[i]/2
            - (z+1)*z*(z-2)*y[i+1]/2 + (z+1)*z*(z-1)*y[i+2]/6)


def predict(ticks, dt, push, single, clock):
    rate, coef = clock
    ages = (ticks[-1]-ticks)*dt
    time = 10*np.arange(400, 1600)
    total = time[:, None]+ages
    full = len(ticks)*abs(coef)*(push/REF)/sqrt(2)
    sinusoid = (coef*np.exp(1j*rate*total)).real.sum(axis=1)*(push/REF)
    traces = interpolate(single-single.mean(), total).sum(axis=1)*(push/REF)
    return full, sinusoid, traces


def evolve(step, setup, grid, ticks, strength):
    state, damping, _, _ = setup
    r = state[0]
    _, h, dt, _ = grid
    cur, old, _ = radial.start(state, dt, 0.)
    sink = np.zeros(1)
    rotor = np.exp(1j*strength*r*r/(100+r*r))
    radius = round(12/h)

    def density():
        return (4*pi*h/dt)*(old[1]*cur[2]-old[2]*cur[1])

    def inspect():
        nonlocal balance
        q = density()
        balance = max(balance, abs(q.sum()+4*pi*h*sink[0]-q0))
        return q

    q0 = density().sum()
    balance, last = 0., 0
    kicks = []
    for j, tick in enumerate(ticks):
        if j:
            cur, old = radial.evolve(step, cur, old, h, dt, int(tick-last), damping, sink)
        last = tick
        before = inspect()
        for layer in (cur, old):
            rotated = (layer[1]+1j*layer[2])*rotor
            layer[1], layer[2] = rotated.real, rotated.imag
        after = inspect()
        kicks.append((j, tick, tick*dt, before.sum(), after.sum(), np.sum(abs(after-before))))
    signal = np.empty(4801 if len(ticks) == 1 else 1601)
    for j in range(len(signal)):
        if j:
            cur, old = radial.evolve(step, cur, old, h, dt, round(10/dt), damping, sink)
        q = inspect()
        signal[j] = q[:radius].sum()+.5*q[radius]
    assert np.isfinite(signal).all()
    return (q0, q.sum(), 4*pi*h*sink[0], balance), kicks, signal


def main():
    step = radial.compile_radial()
    radial.controls(step)
    initial = {g: drive.prepare(*g) for g in GRIDS}
    clocks, reference = {}, {}
    with (HERE/"trials.csv").open("w", newline="") as a, \
         (HERE/"pulses.csv").open("w", newline="") as b, \
         (HERE/"series.csv").open("w", newline="") as c, \
         ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
        trials, pulses, series = (csv.writer(f, lineterminator="\n") for f in (a, b, c))
        trials.writerow(FIELDS.split())
        pulses.writerow("id j tick time before after jump".split())
        series.writerow("id time q12".split())

        def record(index, grid, push, schedule, result, forecast=None):
            totals, kicks, signal = result
            rate, coef = clocks[grid]
            metrics = [None]*7
            if forecast is not None:
                full, sinusoid, traces = forecast
                metrics = [full]
                for start in (0, 600):
                    keep = slice(start, start+600)
                    data = signal[400:-1][keep]
                    metrics.extend((data.std(), (data-sinusoid[keep]).std()/full,
                                    (data-traces[keep]).std()/full))
            trials.writerow((index, *grid, len(kicks), push, schedule, *totals, initial[grid][-1],
                             rate, 2*pi/rate, coef.real, coef.imag, *metrics))
            pulses.writerows((index, *kick) for kick in kicks)
            series.writerows((index, k*10, y) for k, y in enumerate(signal))
            for out in (a, b, c):
                out.flush()
            print("Measured", index, grid, schedule, push, flush=True)

        def single(grid):
            return evolve(step, initial[grid], grid, np.array([0]), REF)

        for i, result in enumerate(pool.map(single, GRIDS)):
            grid = GRIDS[i]
            reference[grid] = result[-1]
            clocks[grid] = calibration(result[-1])
            record(i, grid, REF, "single", result)

        # Freeze every forecast before evolving the first train. A duplicate
        # schedule shares the evolution only when every solver tick matches.
        tests = []
        for grid in GRIDS:
            for push in (REF, .0001):
                for kind in ("fixed", "delay", "clock"):
                    ticks = timing(grid, kind, clocks)
                    prediction = predict(ticks, grid[2], push, reference[grid], clocks[grid])
                    tests.append((grid, push, kind, tuple(ticks), prediction))
        futures = {}
        for grid, push, _, key, _ in tests:
            if (grid, push, key) not in futures:
                futures[grid, push, key] = pool.submit(evolve, step, initial[grid], grid, key, push)
        for i, (grid, push, kind, key, prediction) in enumerate(tests, len(GRIDS)):
            record(i, grid, push, kind, futures[grid, push, key].result(), prediction)


if __name__ == "__main__":
    main()
