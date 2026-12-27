"""Exercise delayed source states in the complex equations of 632."""

import csv
from functools import lru_cache
from math import ceil, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HEADER = ("j u100 v100 y8 s mode I J K R answer supplied split discard "
          "source on off outgoing E")
T = pi/sqrt(2)
EMPTY = 0j, 0j


def receiver(c, p):
    return p*p/2+(1-c*c)**2/4


def source(b, w):
    return abs(w)**2/2+4*(abs(b)**2-1/16)**2


def angular(b, w):
    return (b.conjugate()*w).imag


def launch(q):
    return complex(sqrt(q)), 1j*sqrt(q*(1+16*q))


def integrate(state, beam, link, seconds, rate):
    # RK4 in position and velocity, allowing arbitrary incoming b and b'.
    c, p = state
    b, w = beam
    n = ceil(rate*seconds)
    dt = seconds/n
    half, quarter = dt/2, dt**2/4

    def force(x, y):
        r, q = x*x, abs(y)**2
        return x*(1-r-2*link*q), y*(1-16*q-2*link*r)

    for _ in range(n):
        x0, y0 = force(c, b)
        m, z = c+half*p, b+half*w
        x1, y1 = force(m, z)
        x2, y2 = force(m+quarter*x0, z+quarter*y0)
        x3, y3 = force(c+dt*p+2*quarter*x1, b+dt*w+2*quarter*y1)
        c += dt*(p+dt*(x0+x1+x2)/6)
        b += dt*(w+dt*(y0+y1+y2)/6)
        p += dt*(x0+2*x1+2*x2+x3)/6
        w += dt*(y0+2*y1+2*y2+y3)/6
    return (c, p), (b, w)


def classify(r):
    if r in (.5, 1.):
        return 2
    if r < .5:
        return 0
    return 1 if r < 1 else -1


class Solver:
    def __init__(self, rate):
        self.rate = rate
        self.energy = self.momentum = 0.

    def balance(self, energy, momentum):
        self.energy = max(self.energy, abs(energy))
        self.momentum = max(self.momentum, abs(momentum))

    @lru_cache(maxsize=None)
    def evolve(self, state, beam, linked, duration):
        after, out = integrate(state, beam, linked, duration, self.rate)
        incoming = source(*beam)
        outgoing = source(*out)
        on = linked*state[0]**2*abs(beam[0])**2
        off = -linked*after[0]**2*abs(out[0])**2
        self.balance(receiver(*state)+incoming+on+off-outgoing-receiver(*after),
                     angular(*beam)-angular(*out))
        return after, out, (incoming, on, off, outgoing)

    def split(self, beam, g):
        kept = tuple(sqrt(g)*b for b in beam)
        lost = tuple(sqrt(1-g)*b for b in beam)
        work = -8*g*(1-g)*abs(beam[0])**4
        self.balance(source(*beam)+source(*EMPTY)+work-source(*kept)-source(*lost),
                     angular(*beam)-angular(*kept)-angular(*lost))
        return kept, work, source(*lost)

    def trial(self, key):
        j, a, d, y8, s, mode = key
        h, u, v = j/512, a/100, d/100
        x, y = (y8-8*s)/800, y8/800
        state, _, _ = self.evolve((1., 0.), launch(x), 1, h)
        state, _, _ = self.evolve(state, EMPTY, 0, T+u-h)
        state, out, _ = self.evolve(state, launch(y), 1, h)
        gap = T+v-h
        g = 1/{5: 64, 6: 48}.get(mode, 32)
        if mode in (3, 5, 6):
            state, free, _ = self.evolve(state, out, 0, gap)
            ref, work, discard = self.split(free, g)
            supplied = source(*EMPTY)
        elif mode == 4:
            early, work, discard = self.split(out, g)
            supplied = source(*EMPTY)
            state, ref, _ = self.evolve(state, early, 0, gap)
        else:
            state, _, _ = self.evolve(state, EMPTY, 0, gap)
            if mode == 0:
                ref = launch(y*g)
                supplied, work, discard = source(*ref), 0., 0.
            elif mode == 1:
                ref, work, discard = self.split(launch(y), g)
                supplied = source(*EMPTY)+source(*launch(y))
            else:
                assert mode == 2
                ref, work, discard = self.split(out, g)
                supplied = source(*EMPTY)
        end, _, ledger = self.evolve(state, ref, 1, h)
        energy = receiver(*end)
        r = sqrt(energy/2)/(.01*h)
        b, w = ref
        return (abs(b)**2, 2*(b.conjugate()*w).real, abs(w)**2, r, classify(r),
                supplied, work, discard, *ledger, energy)


def keys(controls):
    timings = ((-2, 0), (2, 0), (0, -40), (0, 40), (-2, 40), (2, -40))
    for j in ((1, 8, 64) if controls else (1, 2, 4, 8, 32, 64, 128, 256)):
        for a, b in (timings if controls else [(0, 0)]):
            for y8 in (32, 39, 46, 53, 64, 75, 82, 89, 96):
                for s in (-1, 0, 1):
                    for mode in range(7):
                        yield j, a, b, y8, s, mode


def write(low, high, controls):
    rows = []
    worst = (0.,)
    for key in keys(controls):
        a, b = low.trial(key), high.trial(key)
        for col, (coarse, fine) in enumerate(zip(a, b, strict=True)):
            worst = max(worst, (abs(coarse-fine), key, col))
        rows.append((*key, *(n if i == 4 else round(10**12*n) for i, n in enumerate(b))))
    print("643 refinement", worst, "rows", len(rows))
    assert len(rows) == (3402 if controls else 1512) and worst[0] < 1e-7
    for solver in (low, high):
        print("rate energy angular", solver.rate, solver.energy, solver.momentum)
        assert max(solver.energy, solver.momentum) < 1e-8
    with (ROOT/("controls.csv" if controls else "tests.csv")).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(HEADER.split())
        table.writerows(rows)


if __name__ == "__main__":
    coarse, fine = Solver(384), Solver(768)
    write(coarse, fine, False)
    write(coarse, fine, True)
