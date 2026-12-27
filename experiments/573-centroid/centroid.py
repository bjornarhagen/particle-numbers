"""573. One more conserved detector reading after two different releases."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source566.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"566-invariants"/"invariants.py"
SPEC = spec_from_file_location("source566", SOURCE)
source = module_from_spec(SPEC)
SPEC.loader.exec_module(source)
wave = source.wave
RATE = 2048
UNIT = 10**10
START, END = 103*256, 124*256
TIES = (116*256+2*433, START+2*440)


def stepper(solver, rate, g):
    first = 1/((2-2**(1/3))*rate)
    middle = 1/rate-2*first
    long = wave.wave_step(solver.k, first)
    reverse = wave.wave_step(solver.k, middle)

    def step(y):
        wave.kick(y, first/2, g)
        wave.drift(y, long)
        wave.kick(y, (first+middle)/2, g)
        wave.drift(y, reverse)
        wave.kick(y, (first+middle)/2, g)
        wave.drift(y, long)
        wave.kick(y, first/2, g)

    return step


def values(solver, y, t):
    _, v, _, w = y
    dv = np.fft.ifft(1j*solver.k*np.fft.fft(v))
    mass = abs(v)**2
    density = .5*(mass+abs(dv)**2+abs(w)**2)+4*mass**2
    energy = solver.dx*np.sum(density)
    p = -solver.dx*np.vdot(w, dv).real
    charge = solver.dx*np.vdot(v, w).imag
    k = solver.dx*np.dot(solver.x, density)-t*p
    return np.array([energy, p, k])/abs(charge), charge


def solve(level):
    m = source.Invariants(level)
    data = np.empty((END-START+1, 6))
    qerr = 0.
    coarse = stepper(m, 128*level, 2)
    step = stepper(m, RATE, 2)
    fine_off = stepper(m, RATE, 0)
    free = stepper(m, 128*level, 0)
    for i, r in enumerate((1, -1)):
        y = m.launch((*source.BASE, 1, r))
        start = m.energy(y, 2)
        _, charge = values(m, y, 0.)
        assert charge < 0
        for _ in range(103*16*level):
            coarse(y)

        for tick in range(START, END+1):
            m.sample(y, 2, start, 30)
            row, c = values(m, y, tick/RATE)
            data[tick-START, 3*i:3*i+3] = row
            qerr = max(qerr, abs(c/charge-1))
            if tick == TIES[i]:
                assert tuple(np.floor(row[:2]*65536+.5)) == (154276, -137322)
                z = y.copy()
                after = start+m.work(y)
                print("tie", m.size, r, tick/RATE, row, flush=True)
                for _ in range(-tick % RATE):
                    fine_off(z)
                current = -(-tick//RATE)
                for stop in (16, 20):
                    for _ in range((stop-current)*128*level):
                        free(z)
                    current = stop
                    m.sample(z, 0, after, 30)
                    out, q = values(m, z, stop)
                    qerr = max(qerr, abs(q/charge-1))
                    print("free", stop, out-row)
                    assert max(abs(out-row)) < 1e-6
            if tick < END:
                step(y)
    print(m.size, "energy, charge, edge", m.balance, qerr, m.edge, flush=True)
    assert m.balance < 1e-5 and qerr < 1e-5 and m.edge < 1e-7
    return data


def panels(x, error):
    radius = error+np.array([80000, 80000, 3760000])
    return np.minimum(x[1:], x[:-1])-radius, np.maximum(x[1:], x[:-1])+radius


def retain(plus, minus):
    lo, hi = plus
    left, right = minus
    m = np.zeros(len(left), dtype=bool)
    p = np.zeros(len(lo), dtype=bool)
    for i in range(0, len(lo), 128):
        clip = slice(i, i+128)
        mask = (lo[clip, 0, None] <= right[:, 0]) & (hi[clip, 0, None] >= left[:, 0])
        mask &= (lo[clip, 1, None] <= right[:, 1]) & (hi[clip, 1, None] >= left[:, 1])
        p[clip] = mask.any(axis=1)
        m |= mask.any(axis=0)
    return (lo[p], hi[p]), (left[m], right[m])


def codes(x, y):
    def rounded(t):
        return list(map(tuple, (131072*t[:, :2]+UNIT)//(2*UNIT)))

    px, my = rounded(x), rounded(y)
    common = set(px).intersection(my)
    print("common codes", len(common))
    assert (154276, -137322) in common
    a = x[[p in common for p in px]]
    b = y[[m in common for m in my]]
    return (a, a), (b, b)


def threshold(positive, negative):
    low, high = positive
    first, last = negative
    if not len(low):
        assert not len(first)
        return (0,)*9
    a, b, c, d = low[:, 2].min(), high[:, 2].max(), first[:, 2].min(), last[:, 2].max()
    if a-d >= c-b:
        return len(low), len(first), a, b, c, d, 1, a+d, a-d
    return len(low), len(first), a, b, c, d, -1, c+b, c-b


def save():
    low, high = solve(1), solve(2)
    change = np.max(abs(low-high))
    print("refinement", change, "largest A", high[:, ::3].max())
    assert change < 1e-6 and high[:, ::3].max() < 2.48
    data = np.rint(high*UNIT).astype(np.int64)
    ticks = np.arange(START, END+1)
    controls = []
    for case in range(2):
        x, y = data[:, :3], data[:, 3:]
        if not case:
            x, y = x[ticks >= 116*256], y[ticks <= 110*256]
        for error in (10000, 20000000):
            a, b = panels(x, error), panels(y, error)
            controls.append((case, 1, error, *threshold(a, b)))
            controls.append((case, 2, error, *threshold(*retain(a, b))))
        controls.append((case, 3, 0, *threshold(*codes(x[::2], y[::2]))))
    for row in sorted(controls):
        print(*row[:5], "threshold and margin", row[-2]/(2*UNIT), row[-1]/(2*UNIT))

    files = [("tests.csv", "t Aplus Bplus kplus Aminus Bminus kminus",
              np.column_stack((ticks, data))),
             ("controls.csv", "case test error plus minus pmin pmax mmin mmax direction sum twice",
              sorted(controls))]
    for path, header, rows in files:
        with (ROOT/path).open("w", newline="") as f:
            result = csv.writer(f, lineterminator="\n")
            result.writerow(header.split())
            result.writerows(rows)
        print(path, len(rows))


if __name__ == "__main__":
    save()
