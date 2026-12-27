"""496. Three readouts from one damped wave, route A."""
import csv
import subprocess
import sys
from math import exp, pi
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
HEADER = ("n ppm j p rule s k call ext peak pt gap swing mean16 diff "
          "space time height shift").split()
PPM = [0]+[d*sign for d in (.1, 1, 3, 10, 30, 100) for sign in (1, -1)]
TESTS = [(n, d) for n in (5, 6, 7, 8, 10, 12) for d in PPM]
MARK = exp(-2.5*pi)
MISSES = []


def observe(trial, target):
    """Find the first successful launch probe independently at every site."""
    n, ppm = trial
    start = pi*target/2

    def field(z):
        return np.exp(1j*(z+ppm*1e-6*np.sin(z)))

    for s in range(1, 10):
        if abs(field(start)-field(start+2*pi*n/2**s)) > 1:
            # Check the partner used by the subsequent half-cell observations.
            if n % (2**s) != 2**(s-1):
                MISSES.append(("launch", n, ppm, target))
            return s
    raise AssertionError(trial)


def evolve(points, freq):
    # All 78 initial data evolve independently on the same time grid.
    n, ppm = np.asarray(TESTS).T
    z = np.arange(points)*(2*pi/points)
    d = ppm*1e-6
    u = np.exp(1j*(z+d[:, None]*np.sin(z)))
    v = -1.25*u
    lap = -(n[:, None]*np.fft.fftfreq(points, 1/points)/2.5)**2

    def force(a, b):
        second = np.fft.ifft(lap*np.fft.fft(a))
        return second-.5*b+(1-np.abs(a)**2)*a

    samples = np.empty((19*freq+2, len(TESTS), 5), dtype=complex)
    h = 1/freq
    for i, sample in enumerate(samples):
        sample[:, :4] = u[:, ::points//4]
        sample[:, 4] = u.mean(axis=1)
        if i == len(samples)-1:
            break
        a = force(u, v)
        vb = v+a*(h/2)
        b = force(u+v*(h/2), vb)
        vc = v+b*(h/2)
        c = force(u+vb*(h/2), vc)
        vd = v+c*h
        e = force(u+vc*h, vd)
        u = u+(v+2*vb+2*vc+vd)*(h/6)
        v = v+(a+2*b+2*c+e)*(h/6)
    assert np.isfinite(samples).all()
    initial, later = samples[0, :, 4], samples[16*freq, :, 4]
    for ix, case in enumerate(TESTS):
        if (abs(initial[ix]+d[ix]/2) > d[ix]**2/2+1e-14
                or (d[ix] and abs(later[ix]) < 100*abs(initial[ix]))):
            MISSES.append(("mean", points, freq, case))
    return np.ascontiguousarray(samples.transpose(1, 2, 0))


def signals(grid, i, j):
    u = grid[i, j]
    return np.abs([u, u-grid[i, 4], (u-grid[i, (j+2) % 4])/2])**2


def vertices(y, freq):
    # Store vertex type, height and time. Parabola with local origin at i.
    delta = np.diff(y)
    assert y[1] < y[0] and np.all(delta != 0)
    events = [("start", float(y[0]), 0.)]
    for i in np.flatnonzero(delta[:-1]*delta[1:] < 0)+1:
        slope = (y[i+1]-y[i-1])/2
        curv = delta[i]-delta[i-1]
        offset = -slope/curv
        assert abs(offset) <= .50001
        t = (i+offset)/freq
        if t <= 19:
            value = max(0., y[i]+slope*offset/2)
            events.append(("max" if curv < 0 else "min", value, t))
    events.append(("end", float(y[-2]), 19.))
    return events


def reader(events, rule):
    k, call, stop, pt, gap = 0, -1, -1, -1, np.inf
    if rule == "L":
        prefix = events[:-1]
        for i, (kind, h, t) in enumerate(prefix):
            if kind == "max":
                gap = min(gap, abs(h-MARK))
                if h <= MARK:
                    prefix = prefix[:i+1]
                    call, stop, pt = (k+1)//2, h, t
                    break
                k += 1
    else:
        prefix = events
        ready = False
        peak, when = -1, -1
        for i, (_, h, t) in enumerate(events):
            gap = min(gap, abs(h-.007), abs(h-.004))
            if h <= .004:
                ready = True
                if peak >= .007:
                    k += 1
                    threshold = exp(-pi*2.5*(.5+.25/k))
                    gap = min(gap, abs(peak-threshold))
                    if peak < threshold:
                        prefix = events[:i+1]
                        call, stop, pt = k-1, peak, when
                        break
                peak = -1
            elif ready and h > peak:
                peak, when = h, t

    swing = min(abs(b[1]-a[1]) for a, b in zip(prefix, prefix[1:]) if b[0] != "end")
    count = len(prefix)-1-int(prefix[-1][0] == "end")
    assert np.isfinite(gap)
    return (k, call, count, stop, pt, gap, swing), prefix


def compare(runs):
    result, vertices_fine = runs[-1]
    types = [v[0] for v in vertices_fine]
    height = shift = 0.
    for values, verts in runs[:-1]:
        if values[:3] != result[:3] or types != [v[0] for v in verts]:
            return result, -1, -1
        for a, b in zip(verts, vertices_fine):
            height = max(height, abs(a[1]-b[1]))
            shift = max(shift, abs(a[2]-b[2]))
    return result, height, shift


def rows():
    grids = (evolve(16, 256), evolve(32, 256), evolve(32, 512))
    for i, (n, ppm) in enumerate(TESTS):
        mean = abs(grids[-1][i, 4, 16*512])
        for j in range(4):
            s = observe((n, ppm), j)
            series = [signals(g, i, j) for g in grids]
            m = TESTS.index((n, -ppm))
            for mesh, (g, y) in enumerate(zip(grids, series)):
                paired = signals(g, m, (j+2) % 4)
                if np.max(np.abs(paired[:, :-1]-y[:, :-1])) > 1e-5:
                    MISSES.append(("sign", n, ppm, 3*j, mesh))
            diff = np.max(np.abs(series[2][1, :-1]-series[2][2, :-1]))
            for p in range(3):
                a, b, c = (y[p] for y in series)
                space = np.max(np.abs(a[:-1]-b[:-1]))
                time = np.max(np.abs(b[:-1]-c[:-1:2]))
                sets = [vertices(a, 256), vertices(b, 256), vertices(c, 512)]
                for rule in ("L", "E"):
                    result, height, shift = compare([reader(v, rule) for v in sets])
                    yield (n, ppm, 3*j, p, rule, s, *result,
                           mean, diff, space, time, height, shift)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = list(rows())
    assert len(data) == 1872
    with (HERE/"tests.csv").open("w", encoding="ascii", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(HEADER)
        for row in data:
            table.writerow((*row[:9], *(format(x, ".13g") for x in row[9:])))
    print("496 A trial, sign and mean misses", len(MISSES), MISSES, flush=True)
    subprocess.run([sys.executable, "-B", str(HERE/"check.py"), "--write"], check=True)
