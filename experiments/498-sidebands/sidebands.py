"""498. Full-ring measurements. Adapted from 496, route A."""
import csv
import subprocess
import sys
from math import exp, pi
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
HEADER = ("m ppm j p rule k call ext peak pt gap swing mean16 side16 "
          "space time height shift").split()
TESTS = [(4, 0)]+[(m, a) for m in range(3, 8) for a in (1, 3, 10, 30, 100, 300, 1000)]
MARK = exp(-2.5*pi)
MISSES = []


def evolve(points, freq):
    m, ppm = np.asarray(TESTS).T
    theta = np.arange(points)*(2*pi/points)
    d = ppm*1e-6
    u = np.exp(1j*(5*theta+d[:, None]*np.sin(m[:, None]*theta)))
    v = -1.25*u
    lap = -(np.fft.fftfreq(points, 1/points)/2.5)**2
    slow = np.arange(-2, 3)
    rotate = np.exp(1j*slow[:, None]*theta[None, :3*points//8:points//8])

    def force(a, b):
        second = np.fft.ifft(lap*np.fft.fft(a))
        return second-.5*b+(1-np.abs(a)**2)*a

    # Eight sites, mean, five slow modes combined at three sites, sideband.
    samples = np.empty((19*freq+2, len(TESTS), 13), dtype=complex)
    h = 1/freq
    for i, sample in enumerate(samples):
        coeff = np.fft.fft(u)/points
        sample[:, :8] = u[:, ::points//8]
        sample[:, 8] = coeff[:, 0]
        sample[:, 9:12] = np.einsum("ij,jk->ik", coeff[:, slow], rotate)
        sample[:, 12] = coeff[np.arange(len(m)), 5-m]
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
    for ix, case in enumerate(TESTS):
        if abs(samples[0, ix, 12]+d[ix]/2) > d[ix]**2/2+1e-14:
            MISSES.append(("launch", points, freq, case))
        g = samples[:-1, ix]
        if m[ix] != 5 and np.max(abs(g[:, 8])) > 1e-5:
            MISSES.append(("mean", points, freq, case))
        if m[ix] % 2 == 0 and np.max(abs(g[:, :3]+g[:, 4:7])) > 1e-5:
            MISSES.append(("opposite", points, freq, case))
    return np.ascontiguousarray(samples.transpose(1, 2, 0))


def signals(grid, i, j):
    g = grid[i]
    u = g[j]
    pair = (u-g[j+4])/2
    six = pair/2 + (g[j+3]+g[(j+5) % 8]-g[j+1]-g[(j+7) % 8])*(2**.5/8)
    if TESTS[i][0] == 4:
        two = (u-np.exp(-1j*pi/4)*g[j+1])/2
        if np.max(abs(six[:-1]-two[:-1])) > 1e-5:
            MISSES.append(("two-site", i, j, len(u)))
    return np.abs([u, u-g[8], pair, u-g[9+j], six])**2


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
    grids = (evolve(64, 256), evolve(128, 256), evolve(128, 512))
    for i, (m, ppm) in enumerate(TESTS):
        mean, side = abs(grids[-1][i, [8, 12], 16*512])
        for j in range(3):
            series = [signals(g, i, j) for g in grids]
            for p in range(5):
                a, b, c = (y[p] for y in series)
                space = np.max(np.abs(a[:-1]-b[:-1]))
                time = np.max(np.abs(b[:-1]-c[:-1:2]))
                sets = [vertices(a, 256), vertices(b, 256), vertices(c, 512)]
                for rule in ("L", "E"):
                    result, height, shift = compare([reader(v, rule) for v in sets])
                    yield (m, ppm, j, p, rule, *result,
                           mean, side, space, time, height, shift)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = list(rows())
    assert len(data) == 1080
    with (HERE/"tests.csv").open("w", encoding="ascii", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(HEADER)
        for row in data:
            table.writerow((*row[:8], *(format(x, ".13g") for x in row[8:])))
    print("498 A launch and symmetry misses", len(MISSES), MISSES, flush=True)
    subprocess.run([sys.executable, "-B", str(HERE/"check.py"), "--write"], check=True)
