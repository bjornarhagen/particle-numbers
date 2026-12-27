"""After a weak push, which compact clouds keep ringing?"""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import pi, sqrt
import os

import numpy as np

import profiles as p
import radial
import spectrum


BASE = (.25, 320, .1)
GRIDS = (BASE, (.25, 512, .1), (.125, 320, .05), (.25, 1024, .1), (.25, 1536, .1))
FREQUENCIES = (.989, .988, .984, .982, .980, .978, .977, .9765, .976, .974, .970, .96, .94)
KEY = "h width dt w kick"
FIELDS = ("q gap predicted length center_start error early mid late frequency "
          "early12 mid12 late12 frequency12")
HISTORY = "time center inner"
END = 24000
STRIDE = 10


def settings():
    subset = os.environ.get("RING_BOX", "all")
    if subset not in ("all", "short", "long"):
        raise ValueError("Choose all, short or long")
    for grid in GRIDS:
        long = grid[1] >= 1024
        if subset != "all" and long != (subset == "long"):
            continue
        for w in FREQUENCIES:
            shared = w in (.988, .982, .978, .9765, .974, .970, .94)
            if grid == BASE or shared:
                yield (*grid, w, .0002)
            if grid == BASE and shared:
                yield (*grid, w, .0001)


def measure(time, y):
    def rms(lo, hi):
        s = y[(time >= lo) & (time < hi)]
        return sqrt(np.mean((s-s.mean())**2))

    # Compare equal-duration intervals, leaving out the immediate response.
    early = rms(1000, 5000)
    mid = rms(10000, 14000)
    late = rms(20000, 24000)
    # A spectrum maximum remains measurable in very weak dispersive tails.
    # Its presence alone does not identify a discrete mode.
    a = y[time >= 8000]
    n = 65536
    bins = np.abs(np.fft.rfft(np.hanning(len(a))*(a-a.mean()), n=n))
    frequency = 2*pi*np.argmax(bins)/(n*STRIDE)
    return early, mid, late, frequency


def trial(step, key):
    h, width, dt, w, kick = key
    r, u, v, w = p.at_frequency(w, h, width)
    f = np.array([u[1:-1], v[1:-1]])
    omega = w*sqrt(1-(w*dt/2)**2)
    q = p.charge(r[1:-1], f, w)*omega/w
    gap, _, rate, length = spectrum.frequency(r[1:-1], f, w, dt)
    if width >= 1024:
        sponge = .6*(np.maximum(r-240, 0)/(width-240))**4
    else:
        sponge = .6*(4*np.maximum(r/width-.75, 0))**2
    stride = round(STRIDE/dt)
    assert abs(stride*dt-STRIDE) < 1e-10
    radius = round(12/h)
    times = np.arange(0, END+1, STRIDE)
    error = 0.
    samples = []
    for sign in (-1, 1):
        cur, old, _ = radial.start((r, u, v, w, omega), dt, sign*kick)
        removed = np.zeros(1)
        data = []
        for t in times:
            if t:
                cur, old = radial.evolve(step, cur, old, h, dt, stride, sponge, removed)
            density = (old[1]*cur[2]-old[2]*cur[1])*(4*pi*h/dt)
            error = max(error, abs(density.sum()+4*pi*h*removed[0]-q))
            center = np.linalg.norm((4*cur[1:, 1]-.5*cur[1:, 2])/(3*h))
            inside = density[:radius].sum()+.5*density[radius]
            data.append((center, inside))
        samples.append(np.array(data))
    change = (samples[1]-samples[0])/(2*kick)
    assert np.isfinite(change).all() and error < 1e-7
    x, y = (measure(times, a) for a in change.T)
    print(key, "observed", round(x[-1], 7), "late/early", round(x[2]/x[0], 5), flush=True)
    return ((*key, q, gap, rate, length, v[0], error, *x, *y),
            [(*key, t, *values) for t, values in zip(times, change)])


def main():
    step = radial.compile_radial()
    radial.controls(step)
    with (p.HERE/"trials.csv").open("w", newline="") as a, \
         (p.HERE/"history.csv").open("w", newline="") as b:
        writers = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        for writer, fields in zip(writers, (FIELDS, HISTORY)):
            writer.writerow((KEY+" "+fields).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for trial_row, history in pool.map(lambda key: trial(step, key), settings()):
                for writer, file, batch in zip(writers, (a, b), ([trial_row], history)):
                    for row in batch:
                        writer.writerow(None if x is None else f"{x:.14g}" for x in row)
                    file.flush()


if __name__ == "__main__":
    main()
