"""Independent fractional-time launch and finite-difference transfer."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay567.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"567-relay"/"check.py"
SPEC = spec_from_file_location("replay567", SOURCE)
relay = module_from_spec(SPEC)
SPEC.loader.exec_module(relay)
fd = relay.fd
OFFSETS = range(-2, 3)


def setting():
    path = HERE/"574-tests.csv"
    if not path.exists():
        path = HERE.parent/"574-coincidence"/"tests.csv"
    with path.open(newline="") as stream:
        row, = [r for r in csv.reader(stream) if r[0] == "1"]
    return int(row[1])/1e12, int(row[2])/1e12


class Replay(relay.Replay):
    def partial(self, y, p, g, duration):
        number = int(duration*512)
        h = duration-number/512
        for j in range(number+1):
            dt = 1/512 if j < number else h
            a = self.field(y, g)
            v2 = p+dt*a/2
            b = self.field(y+dt*p/2, g)
            v3 = p+dt*b/2
            c = self.field(y+dt*v2/2, g)
            v4 = p+dt*c
            d = self.field(y+dt*v3, g)
            y += dt*(p+2*v2+2*v3+v4)/6
            p += dt*(a+2*b+2*c+d)/6

    def ratios(self, y, p):
        scaled = self.values(y, p)[0]
        return (*list(scaled[:2]/abs(scaled[2])), scaled[2]*self.b**2)

    def evaluate(self, key, field, velocity, target, g):
        z, w = field.copy(), velocity.copy()
        relay.vacuum(z, w)
        self.run(z, w, g, 2)
        self.monitor(z, w, g, target)
        if g:
            target += self.work(z)
        energy = self.true_energy(z, w, 0)
        z[1] = w[1] = 0
        target -= energy-self.true_energy(z, w, 0)
        blank = 0.
        for j in OFFSETS:
            self.advance(z, w, 0, 14 if j == -2 else 1)
            self.monitor(z, w, 0, target)
            receiver = np.array([z[0, ::self.sample], w[0, ::self.sample]])
            if g:
                self.data[key+(j,)] = receiver, fd.size2(receiver[0, fd.L])
            else:
                blank = max(blank, np.max(abs(fd.size2(receiver[0])-1)))
        return blank

    def trial(self, alpha, q, s, r):
        y, p = self.begin((96/11, 0, 100*alpha, 66, s, r))
        self.run(y, p, 2, 14)
        self.partial(y, p, 2, q-14)
        self.monitor(y, p, 2, self.start)
        first = self.ratios(y, p)
        free = self.start+self.work(y)
        total = self.true_energy(y, p, 0)
        relay.vacuum(y, p)
        free -= total-self.true_energy(y, p, 0)
        self.partial(y, p, 0, 16-q)
        for k in OFFSETS:
            self.advance(y, p, 0, 30 if k == -2 else 1)
            self.monitor(y, p, 0, free)
            key = s, r, k
            second = self.ratios(y, p)
            self.evaluate(key, y, p, free, 2)
            blank = self.evaluate(key, y, p, free, 0)
            self.costs[key] = first, second, blank

    def simulate(self, details):
        alpha, q = setting()
        for s, r in product((-1, 1), repeat=2):
            self.trial(alpha, q, s, r)
        matches, differs = [self.data[1, r, 0, 0][1] for r in (1, -1)]
        location = max(range(len(matches)), key=lambda i: abs(matches[i]-differs[i]))
        tests, controls = {}, {}
        for key, (field, power) in self.data.items():
            s, r, k, j = key
            second, other = self.data[s, -r, k, j]
            self.symmetry = max(self.symmetry, np.max(abs(field-self.data[-s, -r, k, j][0])))
            margin, signs = [], []
            for i in (317, location):
                a, b = matches[i], differs[i]
                value = (power[i]-(a+b)/2)*np.sign(a-b)
                signs.append(1 if value >= 0 else -1)
                margin.append(value*s*r)
            tests[key] = (relay.length(power-other), relay.length(field-second), power[317],
                          location, power[location], *margin, *signs)
        for key, (first, last, blank) in self.costs.items():
            s, r, k = key
            a, b, _ = self.costs[s, -r, k]
            controls[key] = (*first, np.hypot(first[0]-a[0], first[1]-a[1]),
                              np.hypot(last[0]-b[0], last[1]-b[1]), blank)
        assert self.drift < 1e-5 and max(self.boundary, self.symmetry) < 1e-7
        assert max(v[-1] for v in controls.values()) < 1e-7
        assert len(tests) == 100 and len(controls) == 20
        if details:
            print(self.cells, "drift", self.drift, "edge", self.boundary, "symmetry", self.symmetry,
                  "gap, later, blocked", [max(v[i] for v in controls.values()) for i in (3, 4, 5)],
                  "site", location, "correct", [sum(k[0]*k[1] == v[i] for k, v in tests.items())
                                                for i in (7, 8)], flush=True)
        return tests, controls


def compare(name, header, count, divisor, low, high, details):
    refinement = cross = 0.
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        for key, row in zip(sorted(high), reader, strict=True):
            assert tuple(map(int, row[:count])) == key
            for i, (x, y, z) in enumerate(zip(low[key], high[key], row[count:], strict=True)):
                saved = int(z) if count == 4 and i in (3, 7, 8) else int(z)/divisor
                refinement = max(refinement, abs(x-y))
                cross = max(cross, abs(y-saved))
    if details:
        print(name, "refinement", refinement, "cross", cross)
    assert max(refinement, cross) < 1e-6


def verify(details):
    low, first = Replay(16, 192).simulate(details)
    high, second = Replay(24, 256).simulate(details)
    compare("tests.csv", "sigma rho k j image state fixed site best margin1 margin2 answer1 answer2",
            4, 1e9, low, high, details)
    compare("controls.csv", "sigma rho k A B Q gap later blocked",
            3, 1e12, first, second, details)
    print("576 verified 100 local readouts and 20 common-release controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
