"""Predict size and phase after repeated pushes of a radial cloud. Run python run.py 67."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import pi, sqrt
import os

import numpy as np

import profiles
import radial
import spectrum

HERE = profiles.HERE
WEAK = .0001
TIMES = np.arange(0, 16001, 10)
KEY = "id w h dt radius count ratio alternate push"
TRIAL = (KEY+" interval gap sigma q0 qfinal absorbed balance jump sum_re sum_im "
         "q_re q_im q_rms q_error center_re center_im center_rms center_error")


def cases():
    for w in (.988, .984):
        for h in (.25, .125):
            base = w, h, .4*h, 320
            yield *base, 1, 0., 0, WEAK
            for ratio in (.5, 137/144, 1., 33/32, 17/16, 2.):
                yield *base, 16, ratio, 0, WEAK
            if h == .25:
                for ratio in (15/16, 31/32, 1.5):
                    yield *base, 16, ratio, 0, WEAK
            if w == .988:
                if h == .25:
                    for ratio in (.5, 1.):
                        yield *base, 16, ratio, 1, WEAK
                    for ratio in (1., 65/64):
                        yield *base, 32, ratio, 0, WEAK
                yield *base, 32, 33/32, 0, WEAK
                for ratio in (1., 17/16):
                    yield *base, 16, ratio, 0, .01
    yield .988, .25, .1, 512, 1, 0., 0, WEAK
    for ratio in (1., 17/16):
        yield .988, .25, .1, 512, 16, ratio, 0, WEAK


def prepare(w, h, dt, radius):
    r, u, v, w = profiles.at_frequency(w, h, radius)
    shape = np.array([u[1:-1], v[1:-1]])
    gap, _, sigma, _ = spectrum.frequency(r[1:-1], shape, w, dt)
    assert 0 < sigma < gap
    omega = w*sqrt(1-(w*dt/2)**2)
    sponge = .6*(np.maximum(r-240, 0)/(radius-240))**4
    return (r, u, v, w, omega), sponge, gap, sigma


def schedule(key, prepared):
    _, w, h, dt, radius, count, ratio, alternate, _ = key
    period = 2*pi/prepared[w, .25, .1, 320][-1]
    interval = round(10*ratio*period)/10
    sigma = prepared[w, h, dt, radius][-1]
    j = np.arange(count)
    signs = (-1)**(j*alternate)
    # Each pulse rings for a different time before we start the recording.
    factor = np.mean(signs*np.exp(1j*sigma*(count-1-j)*interval))
    return interval, signs, factor


def measure(step, key, prepared, drive):
    index, w, h, dt, radius, count, ratio, alternate, push = key
    state, sponge, gap, sigma = prepared
    interval, signs, factor = drive
    cur, old, _ = radial.start(state, dt, 0.)
    sink = np.zeros(1)
    r = state[0]
    rotor = np.exp(1j*push*r*r/(100+r*r))
    inner = round(12/h)
    balance = jump = 0.

    def charge():
        return (4*pi*h/dt)*(old[1]*cur[2]-old[2]*cur[1])

    q0 = charge().sum()
    for j, sign in enumerate(signs):
        if j:
            cur, old = radial.evolve(step, cur, old, h, dt, round(interval/dt), sponge, sink)
        before = charge()
        rotation = rotor if sign > 0 else rotor.conj()
        for layer in (cur, old):
            rotated = (layer[1]+1j*layer[2])*rotation
            layer[1], layer[2] = rotated.real, rotated.imag
        after = charge()
        jump = max(jump, np.sum(abs(after-before)))
        for q in (before, after):
            balance = max(balance, abs(q.sum()+4*pi*h*sink[0]-q0))

    series = np.empty((len(TIMES), 2))
    for j, time in enumerate(TIMES):
        if j:
            cur, old = radial.evolve(step, cur, old, h, dt, round(10/dt), sponge, sink)
        density = charge()
        balance = max(balance, abs(density.sum()+4*pi*h*sink[0]-q0))
        series[j, 0] = density[:inner].sum()+density[inner]/2
        series[j, 1] = np.linalg.norm(4*cur[1:, 1]-.5*cur[1:, 2])/(3*h)
    trial = (*key, interval, gap, sigma, q0, density.sum(), 4*pi*h*sink[0],
             balance, jump, factor.real, factor.imag)
    assert np.isfinite(series).all() and np.isfinite(trial).all()
    print("Measured", index, w, h, count, ratio, alternate, push, flush=True)
    return trial, series


def fit(phase, y):
    basis = np.column_stack((np.ones(len(phase)), phase.real, -phase.imag))
    _, a, b = np.linalg.lstsq(basis, y, rcond=None)[0]
    return a+1j*b


def compare(single, series, sigma, factor, count, push):
    phase = np.exp(1j*sigma*TIMES)
    first = (TIMES >= 4000) & (TIMES < 10000)
    last = (TIMES >= 10000) & (TIMES < 16000)
    coherent = fit(phase[first], single[first])*(count*push/WEAK)
    gain = fit(phase[last], series[last])/coherent
    prediction = (phase[last, None]*factor*coherent).real
    observed = series[last]-series[last].mean(axis=0)
    difference = observed-(prediction-prediction.mean(axis=0))

    def relative(y):
        return np.sqrt(2*np.mean(y*y, axis=0))/abs(coherent)

    return np.column_stack((gain.real, gain.imag, relative(observed), relative(difference))).ravel()


def main():
    step = radial.compile_radial()
    radial.controls(step)
    keys = [(index, *case) for index, case in enumerate(cases())]
    # Freeze all profiles, intervals and complex factors before any run.
    prepared = {g: prepare(*g) for g in dict.fromkeys(k[1:5] for k in keys)}
    drives = [schedule(k, prepared) for k in keys]

    def run(k):
        return measure(step, k, prepared[k[1:5]], drives[k[0]])

    with (HERE/"trials.csv").open("w", newline="") as a, \
         (HERE/"series.csv").open("w", newline="") as b, \
         ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
        trials, traces = (csv.writer(f, lineterminator="\n") for f in (a, b))
        trials.writerow(TRIAL.split())
        traces.writerow("id time q12 center".split())
        singles = {}
        for key, (trial, series) in zip(keys, pool.map(run, keys), strict=True):
            index, group = key[0], key[1:5]
            if key[5] == 1:
                singles[group] = series
            tests = compare(singles[group], series, prepared[group][-1], drives[index][-1],
                            key[5], key[-1])
            trials.writerow((*trial, *tests))
            traces.writerows((index, t, q, v) for t, (q, v) in zip(TIMES, series, strict=True))
            a.flush()
            b.flush()


if __name__ == "__main__":
    main()
