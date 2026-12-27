"""Predict a signed surplus from an initial annulus. Run python run.py 68."""
from contextlib import ExitStack
import csv
from pathlib import Path

import numpy as np

import recheck


HERE = Path(__file__).resolve().parent
LAUNCHES = {
    (-1, .75, .75, 0): (("A", 5.5, 0, 0), ("B", 8, 0, 0), ("C", 10, 3, 0)),
    (1, .97, .97, 0): (("D", 5.5, 0, 0), ("E", 8, 0, 0)),
    (1, .972, .968, .25): (("F", 8.5, 0, 2.5),)
}
INDEX = "window h tick"
STRIPS = INDEX+" ray plus_ac minus_ac plus_bd minus_bd forecast_ac forecast_bd edge values"
FRAMES = INDEX+" variant time maximum_error ambiguous positive negative"
ROOTS = INDEX+" variant index x y sign x0 y0 width ar ai br bi cr ci dr di"


def path(u, radius):
    """Counterclockwise from the lower left, once per vertex."""
    lo = len(u)//2-radius
    hi = lo+2*radius
    return np.r_[u[lo, lo:hi], u[lo:hi, hi], u[hi, hi:lo:-1], u[hi:lo:-1, lo]]


def cross(a, b):
    return (a.conj()*b).imag


def minimum(a, b):
    direction = b-a
    u = np.clip(-(a.conj()*direction).real/np.maximum(abs(direction)**2, 1e-300), 0, 1)
    return abs(a+u*direction).min()


def ray(a):
    b = np.roll(a, -1)
    floor = minimum(a, b)
    if floor <= 1e-8:
        return None, floor
    rising = (a.imag <= 0) & (b.imag > 0) & (cross(a,b) > 0)
    falling = (a.imag > 0) & (b.imag <= 0) & (cross(a,b) < 0)
    return int(rising.sum()-falling.sum()), floor


def crossings(a, b, c, d):
    """Count oriented zeros using AC. A cyclic shift uses BD."""
    if min(minimum(x,y) for x,y in ((a,b), (b,c), (c,d), (d,a), (a,c))) <= 1e-8:
        return None, None
    plus = minus = 0
    for x, y, z in ((a,b,c), (a,c,d)):
        area = np.stack([cross(x,y), cross(y,z), cross(z,x)])
        plus += int(np.all(area > 0, axis=0).sum())
        minus += int(np.all(area < 0, axis=0).sum())
    return plus, minus


def annulus(a, h):
    lo, hi = round(3/h), round(7/h)
    offset = abs(np.arange(-hi, hi+1))
    distance = np.maximum(offset[:, None], offset[None, :])
    out = np.full(a.shape, np.nan+1j*np.nan)
    out[distance >= lo] = a[distance >= lo]
    return out


def forecast(label, h, u, previous, strips):
    """Only the initial bands are supplied. Missing values propagate with the stencil."""
    dt = h/2
    radius = round(5/h)
    predicted = []
    for tick in range(round(1/dt)+1):
        b = path(u, radius)
        assert np.isfinite(b).all()
        number, floor = ray(b)
        if tick:
            a = predicted[-1]
            c, d = np.roll(b, -1), np.roll(a, -1)
            p, m = crossings(a, b, c, d)
            r, s = crossings(b, c, d, a)
            ac = None if ac is None or p is None else ac+p-m
            bd = None if bd is None or r is None else bd+r-s
        else:
            p = m = r = s = 0
            ac = bd = number
        assert all(n is None or n == number for n in (ac,bd))
        text = " ".join(map(str, b.view(float)))
        strips.writerow((label, h, tick, number, p, m, r, s, ac, bd, floor, text))
        predicted.append(b)
        if tick == round(1/dt):
            break
        x = u[1:-1, 1:-1]
        axial = u[1:-1, :-2]+u[1:-1, 2:]+u[:-2, 1:-1]+u[2:, 1:-1]
        diag = u[:-2, :-2]+u[:-2, 2:]+u[2:, :-2]+u[2:, 2:]
        accel = (4*axial+diag-20*x)/(6*h*h)+(1-abs(x)**2)*x
        nxt = np.full_like(u, np.nan+1j*np.nan)
        nxt[1:-1, 1:-1] = 2*x-previous[1:-1, 1:-1]+dt**2*accel
        previous, u = u, nxt
    return predicted


def test_window(lib, h, start, inputs, variant, prediction, frames, roots):
    label, time, _, _ = start
    dt = h/2
    radius = round(5/h)
    source, before = inputs
    extent = len(source)//2
    axis = np.arange(-extent, extent+1)*h
    x, y = axis[None, :], axis[:, None]
    taper = np.maximum(0, 1-(x*x+y*y)/2.75**2)**3
    bump = variant*1.4*taper*(np.sin(2.3*x+.4*y+.3)+1j*np.cos(1.9*y-.6*x+.7))
    u, prev = (np.ascontiguousarray(field+bump) for field in (source, before))
    for full, original in ((u, source), (prev, before)):
        assert np.array_equal(annulus(full, h), annulus(original, h), equal_nan=True)
    readings = np.empty(12)
    positions = np.empty((recheck.CAP, 14))
    for tick, edge in enumerate(prediction):
        error = abs(edge-path(u, radius)).max()
        assert error < 1e-9
        lib.measure(u.ctypes.data, prev.ctypes.data, len(u), h, radius, recheck.CAP,
                    positions.ctypes.data, readings.ctypes.data)
        n, ambiguous = map(int, readings[2:4])
        assert readings[0] >= 0 and 0 <= n <= recheck.CAP
        plus = int((positions[:n, 2] == 1).sum())
        frames.writerow((label, h, tick, variant, time+tick*dt, error, ambiguous, plus, n-plus))
        for i, position in enumerate(positions[:n]):
            roots.writerow((label, h, tick, variant, i, *position))
        if tick+1 < len(prediction):
            lib.propagate(u.ctypes.data, prev.ctypes.data, len(u), h, dt, extent-tick-1)
            u, prev = prev, u


def replay(lib, profile, h, launch, windows, strips, frames, roots):
    dt = h/2
    mid, crop = round(36/h), round(7/h)
    n = 2*mid+1
    u = np.empty((n,n), complex)
    prev = np.empty_like(u)
    sign, left, right, offset = launch
    lib.prepare(u.ctypes.data, prev.ctypes.data, n, h, dt, sign, left, right,
                offset, profile.ctypes.data, recheck.DR)
    by_tick = {round(row[1]/dt): row for row in windows}
    stop = max(by_tick)
    assert mid > round(10/h)+stop+1
    for tick in range(stop+1):
        if tick in by_tick:
            start = by_tick[tick]
            label, _, sx, sy = start
            i, j = mid+round(sy/h), mid+round(sx/h)
            region = np.s_[i-crop:i+crop+1, j-crop:j+crop+1]
            inputs = u[region], prev[region]
            initial = [annulus(a, h) for a in inputs]
            prediction = forecast(label, h, *initial, strips)
            for variant in (0, 1, -1):
                test_window(lib, h, start, inputs, variant, prediction, frames, roots)
            print("Forecast", label, h, flush=True)
        if tick < stop:
            lib.propagate(u.ctypes.data, prev.ctypes.data, n, h, dt, round(10/h)+stop-tick-1)
            u, prev = prev, u


def main():
    lib = recheck.solver()
    profile = recheck.radial()
    with ExitStack() as stack:
        def writer(name, columns):
            out = csv.writer(stack.enter_context((HERE/name).open("w", newline="")), lineterminator="\n")
            out.writerow(columns.split())
            return out
        tables = writer("strips.csv", STRIPS), writer("frames.csv", FRAMES), writer("roots.csv", ROOTS)
        for h in (.125, .0625):
            for launch, windows in LAUNCHES.items():
                replay(lib, profile, h, launch, windows, *tables)


if __name__ == "__main__":
    main()
