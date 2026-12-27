"""Three-way change and novelty detection from two uniform contacts."""

import csv
from functools import lru_cache
from itertools import product
from math import ceil, cos, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TESTS = ("j y s position velocity cubic mixed novel direction change "
         "train0 on1 off1 train1 stored probe0 on2 off2 probe1 observer kick")
CONTROLS = "code j y s velocity novel direction change reset observer later"


def energy(c, p):
    return p*p/2+(1-c*c)**2/4


def source(v, q):
    return abs(q)**2/2+4*(abs(v)**2-1/16)**2


def observer(c, p, duration, rate):
    count = ceil(rate*duration)
    dt = duration/count

    def force(x):
        return x*(1-x*x)

    for _ in range(count):
        mid = c+dt*p/2
        a = force(c)
        b = force(mid)
        d = force(mid+dt*dt*a/4)
        e = force(c+dt*p+dt*dt*b/2)
        c += dt*p+dt*dt*(a+b+d)/6
        p += dt*(a+2*b+2*d+e)/6
    return c, p


class Simulation:
    def __init__(self, rate):
        self.rate = rate
        self.worst = 0.

    def balance(self, gap):
        self.worst = max(self.worst, abs(gap))

    def contact(self, c, p, intensity, time, phase, rest=False, g=1):
        v = sqrt(intensity)*complex(cos(phase), sin(phase))
        q = 0j if rest else 1j*sqrt(1+16*intensity)*v
        cost = source(v, q)
        on = g*c*c*abs(v)**2
        initial = energy(c, p)+cost+on
        count = ceil(time*self.rate)
        dt = time/count

        def forces(x, y):
            u, i = x*x, abs(y)**2
            return x*(1-u-2*g*i), y*(1-16*i-2*g*u)

        for _ in range(count):
            mid, wave = c+dt*p/2, v+dt*q/2
            a, z = forces(c, v)
            b, w = forces(mid, wave)
            d, r = forces(mid+dt*dt*a/4, wave+dt*dt*z/4)
            e, f = forces(c+dt*p+dt*dt*b/2, v+dt*q+dt*dt*w/2)
            c += dt*p+dt*dt*(a+b+d)/6
            p += dt*(a+2*b+2*d+e)/6
            v += dt*q+dt*dt*(z+w+r)/6
            q += dt*(z+2*w+2*r+f)/6
        off = -g*c*c*abs(v)**2
        final = source(v, q)
        self.balance(initial+off-final-energy(c, p))
        return c, p, (cost, on, off, final), abs(v)**2-intensity

    @lru_cache(maxsize=None)
    def exposure(self, code, j, x):
        h = j/32
        start = pi/sqrt(2)
        if code == 5:
            start *= 2
        start += {6: -1/16, 7: 1/16, 8: -.25, 9: .25}.get(code, 0.)
        c, p, budget, _ = self.contact(1., 0., x/100, h, 0.,
                                      rest=code == 12, g=int(code != 1))
        stored = energy(c, p)
        c, p = observer(c, p, start-h, self.rate)
        self.balance(energy(c, p)-stored)
        reset = 0.
        if code == 2:
            reset = -energy(c, p)
            c, p = 1., 0.
        return c, p, (*budget, stored), reset

    @lru_cache(maxsize=None)
    def reading(self, code, j, x, y):
        c, p, trained, reset = self.exposure(code, j, x)
        second = j/32*{10: .95, 11: 1.05}.get(code, 1.)
        c, p, budget, kick = self.contact(c, p, y/100, second, pi/7, rest=code == 12)
        return c, p, (*trained, *budget, energy(c, p), kick), reset

    def trial(self, code, j, y, s):
        x = 16-y if code == 3 else y-s+int(code == 4)
        h = j/32
        c, p, ledger, reset = self.reading(code, j, x, y)
        level = -p/(2*h)
        novel = energy(c, p)/h**2
        direction = int(level > .005)-int(level < -.005)
        change = int(novel > 1e-4)
        if code:
            last = energy(*observer(c, p, 3., self.rate))
            self.balance(last-energy(c, p))
            return level, novel, direction, change, reset, energy(c, p), last
        compared = (p-self.reading(0, j, 0, y)[1]-self.reading(0, j, x, 0)[1]
                    +self.reading(0, j, 0, 0)[1])
        return ((c-1)/h**2, level, (p-2*h*(x-y)/100)/h**3, compared/h**3,
                novel, direction, change, *ledger)


def run(rate):
    solver = Simulation(rate)
    tests = {k: solver.trial(0, *k) for k in product(
        (1, 2, 4, 8, 16), range(4, 13), (-1, 0, 1))}
    controls = {k: solver.trial(*k) for k in product(
        range(1, 13), (2, 4), range(4, 13), (-1, 0, 1))}
    print(rate, "worst absolute energy error", solver.worst, flush=True)
    assert solver.worst < 1e-8
    return tests, controls


def save(name, header, low, high):
    worst = max((abs(x-y), key, col) for key in low
                for col, (x, y) in enumerate(zip(low[key], high[key], strict=True)))
    print(name, len(low), "refinement", worst)
    assert worst[0] < 1e-7
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        labels = header.split()
        writer.writerow(labels)
        for key, row in high.items():
            out = [value if label in {"direction", "change"} else round(value*1e12)
                   for label, value in zip(labels[len(key):], row, strict=True)]
            writer.writerow((*key, *out))


if __name__ == "__main__":
    a, b = run(384)
    tests, controls = run(768)
    save("tests.csv", TESTS, a, tests)
    save("controls.csv", CONTROLS, b, controls)
