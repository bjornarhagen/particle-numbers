"""Three contacts using a radial source and symmetric drift/kick steps."""

import csv
from functools import lru_cache
from math import ceil, cos, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
Y = (403, 503, 603, 703, 897, 997, 1097, 1197)
RMS = sqrt(sum(y*y for y in Y)/len(Y))/100
SCALE = 10**12
HEADER = "j u100 v100 y100 s mode Z R linear L answer simple direct before source on off outgoing E"
OMEGA = sqrt(2.)


def keys(replication):
    offsets = [(0, 0)]
    challenges = ([(2, 0), (40, 0), (0, 40)] if replication else
                  [(1, 0), (3, 0), (40, 0), (0, 40), (2, 40), (2, -40)])
    for u, v in challenges:
        offsets.extend([(-u, -v), (u, v)])
    for j in ((1,) if replication else (1, 7)):
        for a, b in offsets:
            for y in (range(400, 1201, 25) if replication else Y):
                for sign in (-1, 0, 1):
                    for mode in range(1 if replication else 9):
                        yield j, a, b, y, sign, mode


def compose(weights, power):
    # Raise the order of a time-symmetric splitting by two.
    w = 1/(2-2**(1/power))
    return [a*b for a in (w, 1-2*w, w) for b in weights]


WEIGHTS = compose(compose([1.], 3), 5)


def energy(state):
    u, p = state
    return .5*p*p+(.5*u*(2+u))**2


def classify(score):
    if score < .5:
        return 0
    if .5 < score < 1:
        return 1
    return -1 if score > 1 else 2


def compare(raw):
    if abs(raw) == .5:
        return 2
    return (raw > .5)-(raw < -.5)


def linear(x, y, z, u, v, h):
    # Exact forced oscillator. Drop the unit complex factor common to all three.
    re = z-y*cos(OMEGA*v)+x*cos(OMEGA*(u+v))
    im = -y*sin(OMEGA*v)+x*sin(OMEGA*(u+v))
    a = OMEGA*h/2
    return sin(a)/a*sqrt(re*re+im*im)


class Solver:
    def __init__(self, rate):
        self.rate = rate
        self.error = 0.

    def monitor(self, difference):
        self.error = max(self.error, abs(difference))

    @lru_cache(maxsize=None)
    def advance(self, state, duration, level=0.):
        # C=1+u, p=C'. Source modulus = sqrt(i0)*r.
        # The source angle drops out by conservation of angular momentum.
        i0 = level/100
        u, p = state
        r, a = 1., 0.
        on = i0*(1+u)**2
        incoming = 1/64+12*i0**2 if i0 else 0.
        count = ceil(duration*self.rate)
        steps = [duration*w/count for w in WEIGHTS]
        for _ in range(count):
            for dt in steps:
                u += p*dt/2
                if i0:
                    r += a*dt/2
                    assert r > .5
                    a += dt*((1+16*i0)/(r*r*r)+r*(1-2*(1+u)**2-16*i0*r*r))
                p -= dt*(1+u)*(u*(2+u)+2*i0*r*r)
                u += p*dt/2
                if i0:
                    r += a*dt/2
        out = u, p
        i1 = i0*r*r
        off = -i1*(1+u)**2
        end = (i0*(a*a+(1+16*i0)/(r*r))/2+4*(i1-1/16)**2) if i0 else 0.
        self.monitor(energy(state)+incoming+on+off-end-energy(out))
        return out, (incoming, on, off, end)

    def read(self, x, y, z, u, v, h):
        start, _ = self.advance((0., 0.), h, x)
        carry, _ = self.advance(start, pi/OMEGA+u-h)
        pair, _ = self.advance(carry, h, y)
        direct = -50*pair[1]/h
        before, _ = self.advance(pair, pi/OMEGA+v-h)
        end, ledger = self.advance(before, h, z)
        score = 100*sqrt(energy(end)/2)/h
        prediction = linear(x, y, z, u, v, h)
        return (z, score, prediction, direct, classify(score), classify(prediction),
                compare(direct), energy(before), *ledger, energy(end))

    def trial(self, key):
        j, a, b, y100, sign, mode = key
        x, y = (y100-100*sign)/100, y100/100
        z = (y/32, 0., y/64, y/24, y/16, .25, RMS/32, (1600-y100)/3200, y/1024)[mode]
        return self.read(x, y, z, a/100, b/100, j/64)


def save(name, pilot, low, high):
    rows, worst = [], (0.,)
    for key in keys(pilot):
        prior, current = low.trial(key), high.trial(key)
        for i, (a, b) in enumerate(zip(prior, current, strict=True)):
            worst = max(worst, (abs(a-b), key, i))
        rows.append((*key, *(x if i in (4, 5, 6) else round(x*SCALE)
                             for i, x in enumerate(current))))
    assert worst[0] < 1e-7
    assert max(low.error, high.error) < 1e-8
    assert len(rows) == (693 if pilot else 5616)
    print(name, len(rows), "refinement", worst, "balances", low.error, high.error)
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(HEADER.split())
        writer.writerows(rows)


if __name__ == "__main__":
    coarse, fine = Solver(128), Solver(256)
    save("tests.csv", True, coarse, fine)
    save("controls.csv", False, coarse, fine)
