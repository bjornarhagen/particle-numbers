"""Momentum acquired from a travelling preparation and a fresh wave."""

import csv
import importlib.util
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"source623.py"
if not PATH.exists():
    PATH = ROOT.parent/"623-observer"/"observer.py"
SPEC = importlib.util.spec_from_file_location("observer", PATH)
SOURCE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SOURCE)

K = np.pi/3
TEST = ("mode r theta s time8 delay4 amp100 limit score measured threshold before "
        "after train0 on1 off1 train1 stored reset probe0 on2 off2 probe1 observer")
CONTROL = "r s time8 twiceBeta D M P scaled"
SIGNS = (-1, 1)


def trials(time):
    for code in range(5):
        if code and time not in (2, 4):
            continue
        amps = (25,) if code else (18, 25)
        delays = (2, 7) if code else (1, 2, 4, 6, 7, 8, 10, 14, 16, 32)
        for r, theta, s, d, amp in product(SIGNS, SIGNS, SIGNS, delays, amps):
            if not code or r == theta:
                yield code, r, theta, s, time, d, amp


def momentum(grid, c, v):
    dx = np.fft.ifft(grid.wave*np.fft.fft(c)).real
    return -np.mean(dx*(v-v.mean(axis=1, keepdims=True)), axis=1)


def formation(grid, y, p, h):
    _, initial, on, _, p0 = grid.accounts(y, p, 1.)
    y, p = grid.advance(y, p, 1., round(h*grid.rate))
    stored, final, work, pc, pv = grid.accounts(y, p, 1.)
    grid.monitor(initial+on-stored-final-work, pc+pv-p0)
    y[:, 1], p[:, 1] = 0., 0.
    return y, p, stored, pc, np.column_stack((initial, on, -work, final))


def second(grid, c, w, theta, bit, amplitude, t):
    v = np.broadcast_to(amplitude*np.exp(1j*(theta*K*grid.x+np.pi/7)), c.shape)
    p = v*1j*bit*np.sqrt(1+K*K+16*amplitude**2)
    y = np.stack([c, v], axis=1)
    vel = np.stack([w, p], axis=1)
    store, e0, on, pc0, pv0 = grid.accounts(y, vel, 1.)
    before = momentum(grid, c.real, w.real)
    y, vel = grid.advance(y, vel, 1., round(grid.rate*t))
    final, e1, work, pc, pv = grid.accounts(y, vel, 1.)
    grid.monitor(store+e0+on-final-e1-work, pc+pv-pc0-pv0)
    c1, w1 = y[:, 0].real.copy(), vel[:, 0].real.copy()
    after = momentum(grid, c1, w1)
    y[:, 1], vel[:, 1] = 0., 0.
    y, vel = grid.advance(y, vel, 0., grid.rate)
    ec, _, _, pq, _ = grid.accounts(y, vel, 0.)
    grid.monitor(ec-final, pq-after)
    return c1, w1, before, after, np.column_stack((e0, on, -work, e1, final))


def moving(grid, time):
    t = time/8
    h = t**2/4
    keys = list(trials(time))
    groups = sorted({key[:2] for key in keys})
    mode, r = np.array(groups).T[:, :, None]
    b = np.where(mode == 3, .99, np.where(mode == 4, 1.01, 1.))/4
    v = b*(1+np.cos(K*grid.x))
    velocity = b*r*K*np.sin(K*grid.x)*(mode != 2)
    y = np.stack([np.ones_like(v), v], axis=1).astype(complex)
    p = np.stack([np.zeros_like(v), velocity], axis=1).astype(complex)
    y, p, ec0, pc0, ledger = formation(grid, y, p, h)
    bank = {}
    previous = 0
    for d in sorted({k[5] for k in keys}):
        y, p = grid.advance(y, p, 0., (d-previous)*grid.rate//4)
        previous = d
        store, _, _, pc, _ = grid.accounts(y, p, 0.)
        grid.monitor(store-ec0, pc-pc0)
        for i, (code, direction) in enumerate(groups):
            c, w = y[i, 0].copy(), p[i, 0].copy()
            if code == 1:
                c.fill(1.)
                w.fill(0.)
            values = (*ledger[i], store[i], -store[i] if code == 1 else 0.)
            bank[code, direction, d] = c, w, values

    columns = [bank[k[0], k[1], k[5]] for k in keys]
    c, w, stage1 = map(np.array, zip(*columns, strict=True))
    _, r, theta, bit, _, d, a = np.array(keys).T[:, :, None]
    a = a/100
    _, _, before, after, stage2 = second(grid, c, w, theta, bit, a, t)
    # Nonconstant coefficients of V² are 1/8 and 1/32.
    mass = 0.
    for n, coeff in ((1, 1/8), (2, 1/32)):
        omega = np.sqrt(2+n*n*K*K)
        mass += .5*(K*n*coeff*np.sin(omega*d/4)/omega)**2
    asym = (512/720)*r*bit*theta*K*a*a*np.sqrt(1+K*K+16*a*a)*mass
    mu = h**4*(5*K*K/1536)
    score = (mu-abs(after))/(h*h*t**6)
    diagnostic = (abs(before)-abs(after))/(h*h*t**6)
    result = np.column_stack((asym, score, diagnostic, np.full_like(after, mu),
                              before, after, stage1, stage2))
    return dict(zip(keys, result, strict=True))


def standing(grid, time):
    t = time/8
    h = t*t/4
    table = {}
    for r in SIGNS:
        v = .25*(np.exp(1j*r*K*grid.x)+.5*np.exp(2j*K*grid.x))
        initial = np.array([[np.ones_like(v), v]])
        y, p, store, momentum0, _ = formation(grid, initial, np.zeros_like(initial), h)
        omega = np.sqrt(2+(2-r)**2*K*K)
        for beta2 in (0, 1, 2):
            delay = np.pi/omega-beta2*t/2
            count = int(np.ceil(delay*grid.rate))
            old = grid.rate
            grid.rate = count/delay
            u, q = grid.advance(y.copy(), p.copy(), 0., count)
            grid.rate = old
            ec, _, _, pc, _ = grid.accounts(u, q, 0.)
            grid.monitor(store-ec, pc-momentum0)
            c, w = (np.repeat(field[:, 0], 2, axis=0) for field in (u, q))
            signs = np.array(SIGNS)[:, None]
            a, b, _, moment, _ = second(grid, c, w, r, signs, .25, t)
            offset = grid.cells//4
            intensity = a*a
            ut = 2*a*b
            contrast = (np.roll(intensity, -offset, axis=1)
                        -np.roll(intensity, offset, axis=1))
            m = np.mean((ut-ut.mean(axis=1, keepdims=True))*contrast, axis=1)
            for i, bit in enumerate(SIGNS):
                direct = intensity[i, offset]-intensity[i, -offset]
                table[r, bit, time, beta2] = np.array(
                    [direct, m[i], moment[i], bit*m[i]/(h*h*t**8)])
    return table


def calculation(size, rate):
    grid = SOURCE.Grid(size, rate)
    tests, controls = {}, {}
    for time in (1, 2, 3, 4, 6):
        tests.update(moving(grid, time))
        if time <= 2:
            controls.update(standing(grid, time))
    print(size, rate, "peak energy and momentum discrepancies", grid.errors, flush=True)
    assert max(grid.errors) < 1e-7
    return tests, controls


def save(name, header, low, high, powers):
    error = np.max([abs(high[k]-low[k]) for k in high], axis=0)
    print(name, len(high), "refinement", error, flush=True)
    assert np.all(error < np.array([1e-5 if p == 10 else 1e-7 for p in powers]))
    rounding = 0
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        for key, row in sorted(high.items()):
            scaled = [round(x*10**p) for x, p in zip(row, powers, strict=True)]
            if len(key) == 7:
                for margin in (1e-16, 1e-12):
                    full = row[3]-abs(row[5])
                    saved = scaled[3]-abs(scaled[5])
                    rounding += ((int(np.sign(full)) if abs(full) > margin else 0)
                                 != (int(np.sign(saved)) if abs(saved) > round(margin*1e18) else 0))
            out.writerow((*key, *scaled))
    print("Rounded decision differences", rounding)


if __name__ == "__main__":
    low_tests, low_controls = calculation(64, 256)
    tests, controls = calculation(128, 512)
    assert len(tests) == 864 and len(controls) == 24
    save("tests.csv", TEST, low_tests, tests, [10]*3+[18]*3+[12]*11)
    save("controls.csv", CONTROL, low_controls, controls, [18]*3+[10])
