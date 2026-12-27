"""Can we read the wavelength from the spatial field without assuming its dispersion?"""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import acos, asin, ceil, pi, sin, sqrt
import os

import numpy as np

import emission
import profiles as p
import radial


SENSORS = np.arange(144, 337, 2)
END, STEP = 560000, 10
WINDOWS = ((80000, 240000, 8), (80000, 240000, 16),
           (240000, 400000, 8), (400000, 560000, 8),
           (80000, 560000, 8), (80000, 560000, 16))
KEY = "h width dt w amplitude quadrant"
TRIAL = "q before corrected error sigma n linear_k coefficient_real coefficient_imag"
FRAME = KEY+" start stop taper"
SIGNAL = ("carrier rate size order frequency distance predicted_k norm_real norm_imag "
          "cosine measured_k outward_real outward_imag inward residual")


def spatial(y, x=SENSORS):
    """Use the sum at equal distances, allowing arbitrary reflected amplitude."""
    lag = 6
    z = y[lag:-lag]
    cosine = np.vdot(z, y[:-2*lag]+y[2*lag:]).real/(2*np.vdot(z, z).real)
    if not -1 < cosine < 1:
        return cosine, None, None, None, None, None
    k = acos(cosine)/(x[lag]-x[0])
    waves = np.exp(1j*np.outer(x, [-k, k]))
    out, back = np.linalg.lstsq(waves, y, rcond=None)[0]
    residual = np.linalg.norm(y-waves@[out, back])/np.linalg.norm(y)
    return cosine, k, out.real, out.imag, abs(back), residual


def measure(t, center, field, h, dt, w, n, taper):
    tau = t-t.mean()
    weight = np.sin(pi*(t-t[0])/(t[-1]-t[0]))**taper
    weight /= weight.sum()
    background = 2*asin(w*dt/2)/dt
    phase = np.unwrap(np.angle(center*np.exp(-1j*background*t)))
    carrier = background+weight@(tau*phase)/(weight@(tau*tau))
    axis = (weight*np.exp(-1j*carrier*tau))@center
    amplitude = 2*weight*(abs(center)-weight@abs(center))
    # Search the entire nonzero sampled band before refining its strongest peak.
    freq = 2*pi/(len(t)*STEP)
    index = np.argmax(abs(np.fft.rfft(amplitude))[1:])+1
    lo, hi = (index-1)*freq, (index+1)*freq

    def response(rate):
        return np.exp(-1j*rate*tau)@amplitude

    for _ in range(40):
        a, b = (2*lo+hi)/3, (lo+2*hi)/3
        if abs(response(a)) < abs(response(b)):
            lo = a
        else:
            hi = b
    rate = .5*(lo+hi)
    norm = axis/abs(axis)*response(rate)**n
    frequency = carrier+n*rate
    threshold = 2*asin(dt/2)/dt
    wave = (weight*np.exp(-1j*frequency*tau))@field
    measured = spatial(wave/norm)
    k = (2*asin(.5*h*sqrt((2*sin(.5*frequency*dt)/dt)**2-1))/h
         if frequency > threshold else None)
    row = (carrier, rate, abs(response(rate)), ceil((threshold-carrier)/rate),
           frequency, frequency-threshold, k, norm.real, norm.imag, *measured)
    return row, wave


def cases():
    # Include a lower-order control. Reserve a finer grid for the weakest line.
    for w in (.98995, .99005, .990074):
        for size in ((.0003,) if w == .98995 else (.0003, .0002)):
            for quadrant in (0, 2):
                yield .25, 1280, .1, w, size, quadrant
    for quadrant in (0, 2):
        yield .125, 896, .05, .990074, .0003, quadrant


def trial(step, key):
    h, width, dt, w, scale, j = key
    r, u, v, _ = p.at_frequency(w, h, width)
    f = np.array([u, v])[:, 1:-1]
    n, gap, sigma, k, mode, coef = emission.harmonics(r[1:-1], f, w, dt)
    cur, old, stats = emission.launch(r, u, v, dt, w, (sigma, mode), scale, j*pi/2)
    return monitor(step, key, r, n, sigma, k, coef, cur, old, stats)


def monitor(step, key, r, n, sigma, k, coef, cur, old, stats):
    h, width, dt, w = key[:4]
    gamma = .6*(np.maximum(r-352, 0)/(width-352))**6
    probes = np.rint(SENSORS/h).astype(int)
    removed = np.zeros(1)
    t = np.arange(0, END+1, STEP)
    centers = np.empty(len(t), complex)
    readings = np.empty((len(t), len(probes)), complex)
    error = 0.
    for i, time in enumerate(t):
        if time:
            cur, old = radial.evolve(step, cur, old, h, dt, round(STEP/dt), gamma, removed)
        if time % 500 == 0:
            q = 4*pi*h*((old[1]@cur[2]-old[2]@cur[1])/dt+removed[0])
            error = max(error, abs(q-stats[0]))
        if time % 140000 == 0:
            print(key, time, flush=True)
        x, y = (4*cur[1:, 1]-.5*cur[1:, 2])/(3*h)
        centers[i] = complex(x, y)
        readings[i] = cur[1, probes]+1j*cur[2, probes]
    assert np.isfinite(readings).all() and error < 1e-7
    signals, sensors = [], []
    for start, stop, taper in WINDOWS:
        use = (t >= start) & (t <= stop)
        result, wave = measure(t[use], centers[use], readings[use], h, dt, w, n, taper)
        columns = (*key, start, stop, taper)
        signals.append((*columns, *result))
        sensors.extend((*columns, x, z.real, z.imag) for x, z in zip(SENSORS, wave))
    print(key, "expected vs inferred", result[6], result[-5], flush=True)
    return [(*key, *stats, error, sigma, n, k, coef.real, coef.imag)], signals, sensors


def main():
    step = radial.compile_radial()
    radial.controls(step)
    record(lambda key: trial(step, key))


def record(run):
    with (p.HERE/"trials.csv").open("w", newline="") as a, \
         (p.HERE/"signals.csv").open("w", newline="") as b, \
         (p.HERE/"sensors.csv").open("w", newline="") as c:
        writers = [csv.writer(f, lineterminator="\n") for f in (a, b, c)]
        headers = (KEY+" "+TRIAL, FRAME+" "+SIGNAL, FRAME+" radius real imag")
        for writer, labels in zip(writers, headers):
            writer.writerow(labels.split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for batches in pool.map(run, cases()):
                for writer, file, rows in zip(writers, (a, b, c), batches):
                    writer.writerows(rows)
                    file.flush()


if __name__ == "__main__":
    main()
