"""Real-field independent replay with centered finite differences and symplectic steps."""

import argparse
import csv
import importlib.util
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"replay623.py"
if not PATH.exists():
    PATH = ROOT.parent/"623-observer"/"check.py"
SPEC = importlib.util.spec_from_file_location("replay", PATH)
TOOLS = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(TOOLS)


def labels():
    sig = [-1, 1]
    main = list(product([0], sig, sig, sig, [1, 2, 3, 4, 6],
                        [1, 2, 4, 6, 7, 8, 10, 14, 16, 32], [18, 25]))
    main.extend((m, r, r, s, j, k, 25) for m, r, s, j, k in
                product(range(1, 5), sig, sig, (2, 4), (2, 7)))
    return main, list(product(sig, sig, [1, 2], [0, 1, 2]))


def center(x):
    return x-x.mean(axis=1)[:, None]


def momentum(grid, y, v):
    return np.mean((center(v)@grid.dx)*center(y), axis=1)


def first(grid, stamp, groups):
    u = np.zeros((len(groups), 3, grid.period))
    p = np.zeros_like(u)
    u[:, 0] = 1.
    for i, (mode, r) in enumerate(groups):
        if mode == -1:
            u[i, 1] = np.cos(grid.angle)/4+np.cos(2*grid.angle)/8
            u[i, 2] = r*np.sin(grid.angle)/4+np.sin(2*grid.angle)/8
        else:
            b = [1., 1., 1., .99, 1.01][mode]/4
            u[i, 1] = b*(1+np.cos(grid.angle))
            if mode != 2:
                p[i, 1] = -r*((u[i, 1]-b)@grid.dx)
    _, _, training, p0, on = grid.energy(u, p)
    grid.advance(u, p, 1., grid.rate*stamp**2//256)
    stored, pc, recoil, p1, work = grid.energy(u, p)
    grid.audit(stored+recoil+work-training-on, p1-p0)
    return (u[:, :1].copy(), p[:, :1].copy(), stored, pc,
            np.array([training, on, -work, recoil]).T)


def receive(grid, t, c, w, theta, bit, amp):
    y = np.zeros((len(theta), 3, grid.period))
    v = np.zeros_like(y)
    y[:, 0], v[:, 0] = c, w
    angle = theta[:, None]*grid.angle+np.pi/7
    y[:, 1], y[:, 2] = amp[:, None]*np.cos(angle), amp[:, None]*np.sin(angle)
    speed = (bit*np.sqrt(1+(np.pi/3)**2+(4*amp)**2))[:, None]
    v[:, 1], v[:, 2] = -speed*y[:, 2], speed*y[:, 1]
    initial, _, probe, p0, on = grid.energy(y, v)
    grid.advance(y, v, 1., round(grid.rate*t))
    observer, _, recoil, p1, coupling = grid.energy(y, v)
    grid.audit(initial+probe+on-observer-recoil-coupling, p1-p0)
    released = momentum(grid, y[:, 0], v[:, 0])
    y2, v2 = y[:, :1].copy(), v[:, :1].copy()
    grid.advance(y2, v2, None, grid.rate)
    ec, pc = grid.energy(y2, v2)
    grid.audit(ec-observer, pc-released)
    return y[:, 0], v[:, 0], released, np.array([probe, on, -coupling, recoil, observer]).T


def batch(grid, stamp, keys, out):
    settings = sorted({(k[0], k[1]) for k in keys})
    c, w, energy, impulse, training = first(grid, stamp, settings)
    sample = {}
    position = 0
    for delay in sorted({k[5] for k in keys}):
        grid.advance(c, w, None, (delay-position)*grid.rate//4)
        position = delay
        ec, pc = grid.energy(c, w)
        grid.audit(ec-energy, pc-impulse)
        for i, (m, r) in enumerate(settings):
            x, v = c[i, 0].copy(), w[i, 0].copy()
            reset = 0.
            if m == 1:
                x[:], v[:] = 1., 0.
                reset = -ec[i]
            sample[m, r, delay] = x, v, [*training[i], ec[i], reset]
    inputs = [sample[k[0], k[1], k[5]] for k in keys]
    x, v, stored = [np.array(items) for items in zip(*inputs, strict=True)]
    before = momentum(grid, x, v)
    _, r, theta, target, _, delay, power = np.array(keys).T
    a = power*.01
    t, h = stamp/8, stamp**2/256
    _, _, after, probe = receive(grid, t, x, v, theta, target, a)
    # Independent threshold and limit by spatial quadrature.
    k = np.pi/3
    source = (1+np.cos(grid.angle))/4
    derivative = -source*np.sin(grid.angle)*(k/2)
    threshold = np.mean(derivative**2)*h**4/3
    for i, key in enumerate(keys):
        force = np.zeros_like(derivative)
        for n in (1, 2):
            basis = np.sin(n*grid.angle)
            freq = np.hypot(np.sqrt(2), n*k)
            projection = 2*np.mean(derivative*basis)
            force += basis*projection*np.sin(freq*delay[i]/4)/freq
        current = theta[i]*a[i]**2*k*np.sqrt(1+k*k+16*a[i]**2)
        limit = 32*r[i]*target[i]*current*np.mean((4*force)**2)/720
        scale = 16/t**10
        values = [limit, scale*(threshold-abs(after[i])),
                  scale*(abs(before[i])-abs(after[i])), threshold, before[i],
                  after[i], *stored[i], *probe[i]]
        out[key] = np.array(values)


def nodes(grid, stamp, keys, out):
    c, w, ec, pc, _ = first(grid, stamp, [(-1, -1), (-1, 1)])
    t = stamp/8
    prepared = {}
    for j, r in enumerate((-1, 1)):
        frequency = np.sqrt(2+((2-r)*np.pi/3)**2)
        for b in (0, 1, 2):
            delay = np.pi/frequency-b*t/2
            x, v = c[j:j+1].copy(), w[j:j+1].copy()
            count = int(grid.rate*delay)
            grid.advance(x, v, None, count)
            original = grid.steps
            grid.steps = [a*(grid.rate*delay-count) for a in original]
            grid.advance(x, v, None, 1)
            grid.steps = original
            energy, momentum0 = grid.energy(x, v)
            grid.audit(energy-ec[j], momentum0-pc[j])
            prepared[r, b] = x[0, 0], v[0, 0]
    pairs = [prepared[k[0], k[3]] for k in keys]
    x, v = map(np.array, zip(*pairs, strict=True))
    r, s, _, _ = np.array(keys).T
    a, b, p, _ = receive(grid, t, x, v, r, s, np.full(len(keys), .25))
    u = a*a
    line = grid.period//4
    raw = u[:, 3*line]-u[:, line]
    derivative = center(2*a*b)
    # Pair the two directions around each quarter turn.
    contrast = np.mean(derivative*np.roll(u, -line, axis=1)
                       -np.roll(derivative, -line, axis=1)*u, axis=1)
    for i, key in enumerate(keys):
        out[key] = np.array([raw[i], contrast[i], p[i], s[i]*contrast[i]*16/t**12])


def replay(cells, rate, main, control, details):
    grid = TOOLS.Replay(cells, rate)
    result = {}
    for j in (1, 2, 3, 4, 6):
        batch(grid, j, [k for k in main if k[4] == j], result)
        if j <= 2:
            nodes(grid, j, [k for k in control if k[2] == j], result)
    if details:
        print("Cells rate balances", cells, rate, grid.worst, flush=True)
    assert max(grid.worst) < 1e-7
    return result


def read(file, names, digits, keys):
    data = {}
    with (ROOT/file).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == names.split()
        for key, row in zip(keys, reader, strict=True):
            values = list(map(int, row))
            assert tuple(values[:len(key)]) == key
            data[key] = np.array([x/10**p for x, p in
                                  zip(values[len(key):], digits, strict=True)])
    return data


def prediction(row, floor):
    gap = row[3]-abs(row[5])
    return int(np.sign(gap)) if abs(gap) > floor else 0


def verify(details):
    main, control = labels()
    headers = ("mode r theta s time8 delay4 amp100 limit score measured threshold before "
               "after train0 on1 off1 train1 stored reset probe0 on2 off2 probe1 observer")
    tests = read("tests.csv", headers, [10]*3+[18]*3+[12]*11, main)
    checks = read("controls.csv", "r s time8 twiceBeta D M P scaled", [18]*3+[10], control)
    low = replay(72, 256, main, control, details)
    high = replay(108, 512, main, control, details)
    for dataset, cols in [(tests, [0, 1, 2]), (checks, [3])]:
        refinement = np.max([abs(high[k]-low[k]) for k in dataset], axis=0)
        cross = np.max([abs(high[k]-dataset[k]) for k in dataset], axis=0)
        if details:
            print("Rows", len(dataset), "refine", refinement, "cross", cross)
        tol = np.full_like(cross, 1e-7)
        tol[cols] = 1e-5
        assert np.all(refinement < tol) and np.all(cross < tol)
    differences = []
    for floor in (1e-16, 1e-12):
        for key, row in tests.items():
            saved = prediction(row, floor)
            repeat = prediction(high[key], floor)
            if saved != repeat:
                differences.append((key, floor, saved, repeat))
        if details:
            for j in (1, 2, 3, 4, 6):
                keys = [k for k in main if k[0] == 0 and k[4] == j]
                print(floor, j, Counter(k[1]*k[2]*k[3]*prediction(high[k], floor)
                                        for k in keys))
    if details:
        print("Decision differences", len(differences), differences[:5])
        print("Standing signs", Counter((k[-1], int(k[1]*np.sign(high[k][1])))
                                        for k in control))
    assert not differences
    assert all(np.sign(checks[k][1]) == np.sign(high[k][1]) for k in control)
    print("628 verified", len(main), "travelling and", len(control), "standing trials")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
