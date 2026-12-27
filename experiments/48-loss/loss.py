"""Try to distinguish a coherent outgoing harmonic from total absorbed charge."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import asin, ceil, pi
import os

import numpy as np

import decay
import emission
import prepare
import profiles as p
import radial


REGULAR = (.9875, .98945, .98985)
EDGE = .989073
BONDS = (224, 256, 288, 320)
OFFSETS = (-1., -.25, 0., .25, 1.)
INTERVALS = ((32000, 160000), (160000, 288000))
HEADERS = {
    "forecasts": decay.KEY+" "+decay.THEORY,
    "starts": decay.RUN+" q before corrected error removed",
    "windows": decay.RUN+" start stop rate size rate4 size4 lost",
    "spectra": decay.RUN+(" start stop carrier rate size order distance offset radius "
                          "left_re left_im right_re right_im current"),
}


def cases():
    for w in REGULAR:
        for phase in range(4):
            for a in (.0004, .0006, .0008):
                yield .25, 896, .1, w, a, phase
    for width in (896, 1280):
        for phase in (0, 2):
            for a in (.0004, .0008):
                yield .25, width, .1, EDGE, a, phase


def forecast(grid):
    info, theory = decay.predict(*grid)
    if theory[0] > 2:
        info, _ = prepare.prepare(*grid)
    return info, theory


def project(time, center, field, h, dt, w, n):
    """Project both ends of each bond. Assign neither a direction nor a wave number."""
    tau = time-time.mean()
    weight = np.cos(pi*tau/(time[-1]-time[0]))**8
    weight /= weight.sum()
    ref = 2*asin(w*dt/2)/dt
    phase = np.unwrap(np.angle(center*np.exp(-1j*ref*time)))
    carrier = ref+(weight*tau)@phase/((weight*tau)@tau)
    rate, size = decay.peak(tau, weight, np.abs(center))
    gap = 2*asin(dt/2)/dt-carrier
    meta = time[0], time[-1], carrier, rate, size, ceil(gap/rate), n*rate-gap
    for offset in OFFSETS:
        freq = carrier+(n+offset)*rate
        wave = ((weight*np.exp(-1j*freq*tau))@field).reshape(-1, 2)
        for radius, (left, right) in zip(BONDS, wave, strict=True):
            current = -4*pi*(left.conjugate()*right).imag/h
            yield (*meta, offset, radius, left.real, left.imag, right.real, right.imag, current)


def run(step, forecast_data, key):
    h, width, dt, w, amplitude, quadrant = key
    info, theory = forecast_data
    n = theory[0]
    r, u, v, sigma, mode = info[:5]
    angle = pi*quadrant/2
    if n == 2:
        cur, old, stats = emission.launch(r, u, v, dt, w, (sigma, mode), amplitude, angle)
    else:
        cur, old, stats = prepare.layers(info, dt, w, amplitude, angle)
    gamma = .6*(np.maximum(r-352, 0)/(width-352))**6
    sites = np.array([round(b/h)+j for b in BONDS for j in (0, 1)])
    removed = np.zeros(1)
    t = np.arange(0, INTERVALS[-1][1]+1, decay.STEP)
    center = np.empty(len(t), complex)
    shell, absorbed = np.empty((2, len(t)))
    field = np.empty((len(t), len(sites)), complex)
    error = 0.
    for i, time in enumerate(t):
        if time:
            cur, old = radial.evolve(step, cur, old, h, dt, round(decay.STEP/dt), gamma, removed)
        absorbed[i] = 4*pi*h*removed[0]
        if time % 500 == 0:
            q = 4*pi*h*(old[1]@cur[2]-old[2]@cur[1])/dt
            error = max(error, abs(q+absorbed[i]-stats[0]))
        x, y = (4*cur[1:, 1]-.5*cur[1:, 2])/(3*h)
        center[i] = complex(x, y)
        shell[i] = np.linalg.norm(cur[1:, round(4/h)])/4
        field[i] = cur[1, sites]+1j*cur[2, sites]
    if not np.isfinite(field).all() or not np.isfinite(center).all():
        raise ArithmeticError(("unresolved launch", key))
    windows, spectra = [], []
    for start, stop in INTERVALS:
        mask = (t >= start) & (t <= stop)
        # Reuse the four 32,000-unit windows of 42. The time shift puts
        # these samples on the original 32,000 to 160,000 time axis.
        shift = start-decay.PERIOD
        rows = decay.series(t[mask]-shift, abs(center[mask]), shell[mask], absorbed[mask])
        windows.extend((*key, a+shift, b+shift, *values) for a, b, *values in rows)
        lines = project(t[mask], center[mask], field[mask], h, dt, w, n)
        spectra.extend((*key, *row) for row in lines)
    print(key, "linear and measured orders", n, spectra[-1][11], flush=True)
    return (*key, *stats, error, absorbed[-1]), windows, spectra


def main():
    step = radial.compile_radial()
    radial.controls(step)
    prepared = {}
    with (p.HERE/"forecasts.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(HEADERS["forecasts"].split())
        for grid in dict.fromkeys(key[:4] for key in cases()):
            prepared[grid] = forecast(grid)
            writer.writerow((*grid, *prepared[grid][1]))
    with (p.HERE/"starts.csv").open("w", newline="") as a, \
         (p.HERE/"windows.csv").open("w", newline="") as b, \
         (p.HERE/"spectra.csv").open("w", newline="") as c:
        files = (a, b, c)
        writers = [csv.writer(file, lineterminator="\n") for file in files]
        for writer, name in zip(writers, ("starts", "windows", "spectra")):
            writer.writerow(HEADERS[name].split())

        def trial(key):
            return run(step, prepared[key[:4]], key)

        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for launch, windows, spectra in pool.map(trial, cases()):
                for file, writer, rows in zip(files, writers, ([launch], windows, spectra)):
                    writer.writerows(rows)
                    file.flush()


if __name__ == "__main__":
    main()
