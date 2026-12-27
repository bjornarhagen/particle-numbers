"""Read a three-site detector bar after a collision. Fourier evolution."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source551.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"551-packets"/"packets.py"
SPEC = spec_from_file_location("source551", SOURCE)
wave = module_from_spec(SPEC)
SPEC.loader.exec_module(wave)
KEY = "den a signal reference sigma rho g j i"
T = .067
SIGNS = (-1, 1)


def measure(profile, site, first, parity):
    mid = profile[site]
    assert first > 0 and mid > 0
    curve = {}
    for h in (1, 3, 4, 5):
        curve[h] = (2*mid-profile[site-h]-profile[site+h])/mid

    left, right = profile[site-4], profile[site+4]
    other, center = left+right, (2-T)*mid
    gain = parity*(other-center)/(other+center)
    answer = 1 if other >= center else -1
    old = 1 if mid <= .57453*first else -1
    for g in (.01, .1, 1., 10., 100.):
        assert (1 if g*left+g*right >= (2-T)*(g*mid) else -1) == answer

    worst = min(parity*(left*(1+.001*a)+right*(1+.001*b)
                        -(2-T)*mid*(1+.001*c)+1e-7*(d+e-(2-T)*f))
                for a, b, c, d, e, f in product(SIGNS, repeat=6))
    bound = (other+center)*(gain-.001) - (4-T)*1e-7
    assert abs(bound-worst) < 1e-15 and (bound > 0) == (worst > 0)
    main = mid/first, old, curve[4], answer, gain, int(worst > 0)
    adjusted = [1 if curve[h] <= T*(h/4)**2 else -1 for h in (1, 3, 5)]
    fixed = [1 if curve[h] <= T else -1 for h in (3, 5)]
    return (*main, curve[1], curve[3], curve[5], *adjusted, *fixed)


def advance(method, state, g, ticks):
    # Continue in ticks of 1/16 of a time unit.
    wave.kick(state, method.a/2, g)
    for step in range(ticks*(method.rate//16)):
        if step:
            wave.kick(state, method.a, g)
        wave.drift(state, method.long)
        wave.kick(state, (method.a+method.b)/2, g)
        wave.drift(state, method.reverse)
        wave.kick(state, (method.a+method.b)/2, g)
        wave.drift(state, method.long)
    wave.kick(state, method.a/2, g)


def simulate(level):
    method = wave.Simulation(level)
    x = method.x
    assert x[317*level] == -8.375 and x[456*level] == 9
    edge = np.abs(x) >= 40
    fractions = {g: [] for g in (0, 2, 16)}
    work = []
    rows = {}
    for n, a, amp, ref in product((24, 48, 72), (-6, 5), (67, 74), (67, 74)):
        f, df = wave.bump(x+9-a/8)
        h, dh = wave.bump(x-9)
        assert not np.any(f*h)
        copies = {}
        for s, r in product(SIGNS, repeat=2):
            tag = (n, a, amp, ref, s, r)
            state = wave.launch(x, -1, n)
            state[0] = np.exp(.01j*(s*amp*f+r*ref*h))
            state[2] = .01j*(-s*amp*df+r*ref*dh)*state[0]
            first = abs(state[1, 456*level])**2
            start = method.energy(state, 2)
            method.evolve(state, 2, 16)
            # Removing g=2 changes only the cross term in the potential.
            jump = 96/method.size*np.sum((1-abs(state[0])**2)*abs(state[1])**2)
            assert abs(method.energy(state, 0)-method.energy(state, 2)-jump) < 1e-12
            work.append(jump)

            def observe(y, active, expected, label, j):
                method.balance = max(method.balance, abs(method.energy(y, active)/expected-1))
                tails = y[:, edge]
                tails[0] -= 1
                method.edge = max(method.edge, np.max(abs(tails)))
                if s == -1:
                    copies[r, label, j] = y.copy()
                else:
                    pair = copies[-r, label, j]
                    pair[::2] = pair[::2].conj()
                    method.sign = max(method.sign, np.max(abs(pair-y)))
                profile = abs(y[1, ::level])**2
                fractions[label].append(np.sum(profile[wave.SAMPLE <= -2])/np.sum(profile))
                if label != 16:
                    for i in (-1, 0, 1):
                        rows[tag+(label, j, i)] = measure(profile, 317+i, first, s*r)

            observe(state, 2, start, 16, 0)
            for g in (0, 2):
                y = state.copy()
                for j in range(-2, 3):
                    advance(method, y, g, 62 if j == -2 else 1)
                    observe(y, g, start+(jump if not g else 0.), g, j)
    print("grid", method.size, "drift", method.balance, "edge", method.edge,
          "sign", method.sign, "work", min(work), max(work),
          "min left", {k: float(min(v)) for k, v in fractions.items()}, flush=True)
    assert method.balance < 1e-5 and method.edge < 1e-7 and method.sign < 1e-8
    assert len(rows) == 2880
    return rows


def report(table):
    for g in (0, 2):
        for central in (True, False):
            group = [(k[4]*k[5], v) for k, v in table.items()
                     if k[6] == g and (not central or k[7:] == (0, 0))]
            correct = [sum(p == v[i] for p, v in group) for i in (1, 3, 9, 10, 11, 12, 13)]
            print("g", g, "central only", central, len(group), "old, new, adjusted, fixed", correct,
                  "robust", sum(v[5] for p, v in group), "min gain", min(v[4] for p, v in group),
                  "max same", max(v[2] for p, v in group if p == 1),
                  "min opposite", min(v[2] for p, v in group if p == -1))
            print("new errors from spacing alone",
                  [sum(p == v[3] and p != v[i] for p, v in group) for i in (12, 13)])


def save(table, name, columns, indices):
    with (ROOT/name).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(KEY.split()+columns.split())
        for key, values in sorted(table.items()):
            row = [round(1e7*values[i]) if i in (0, 2, 4, 6, 7, 8)
                   else values[i] for i in indices]
            out.writerow((*key, *row))
    print(name, len(table))


if __name__ == "__main__":
    low = simulate(1)
    high = simulate(2)
    change = max(abs(a-b) for key in high for a, b in zip(low[key], high[key]))
    print("refinement", change)
    assert change < 1e-5
    report(high)
    save(high, "tests.csv", "center old curve answer gain robust", range(6))
    save(high, "controls.csv", "c1 c3 c5 a1 a3 a5 f3 f5", range(6, 14))
