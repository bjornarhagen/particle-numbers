"""Independent scaled-field RK4 replay of the two contact stages."""

import argparse
import csv
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay576.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"576-receiver"/"check.py"
SPEC = spec_from_file_location("replay576", SOURCE)
prior = module_from_spec(SPEC)
SPEC.loader.exec_module(prior)


class Replay(prior.Replay):
    def monitor(self, y, p, g, expected):
        super().monitor(y, p, g, expected)
        far = abs(self.x) >= 46
        tail = y[:, far]
        tail[0] -= 1
        self.far = max(self.far, np.max(abs(tail)), np.max(abs(p[:, far])))

    def observe(self, y, p):
        # 566 puts the interaction term on the first field's account.
        # Remove it even for snapshots taken after coupling is disabled.
        v, c = self.values(y, p)
        free = self.b**2*np.array([c, v[:2]])
        free[0, 0] += self.work(y)
        assert abs(free[:, 0].sum()-self.true_energy(y, p, 0)) < 1e-12
        return free

    def series(self, y, p):
        v, w = self.b*y[1], self.b*p[1]
        grad = np.zeros_like(v)
        for j, weight in enumerate(self.weights, 1):
            grad += (j*weight/(2*self.cells))*(np.roll(v, -j)-np.roll(v, j))
        space = 2*(v.conj()*grad).real
        time = 2*(v.conj()*w).real
        return 2*np.sum(prior.fd.size2(v)**2)/self.cells, -np.sum(space*time)/(3*self.cells)

    def transmit(self, y, p, rho, time):
        z, w = y.copy(), p.copy()
        prior.relay.vacuum(z, w)
        empty, velocity = z.copy(), w.copy()
        incoming = self.observe(z, w)[1]
        coeff = self.series(z, w)
        last = 0
        for ticks in (1, 2, 4, 8, 16, 32, 48, 64):
            duration = Fraction(ticks-last, 2)   # In eighths for 565.
            last = ticks
            self.advance(empty, velocity, 0, duration)
            self.monitor(empty, velocity, 0, incoming[0])
            blocked = np.max(abs(self.observe(empty, velocity)[0]))
            self.advance(z, w, 2, duration)
            self.monitor(z, w, 2, incoming[0])
            released = self.observe(z, w)
            work = self.true_energy(z, w, 0)-self.true_energy(z, w, 2)
            errors = np.sum(released, axis=0)-incoming
            errors[0] -= work
            u, q = z.copy(), w.copy()
            samples = [released]
            for _ in range(3):
                self.run(u, q, 0, 1)
                self.monitor(u, q, 0, incoming[0]+work)
                samples.append(self.observe(u, q))
            change = np.max(abs(np.array(samples)-released), axis=(0, 2))
            key = rho, time, ticks
            self.data[key] = np.array(samples)[:, 0, :], coeff
            self.costs[key] = (*incoming, work, *released[1], *errors, *change, blocked)

    def trial(self, rho):
        amplitude, q = prior.setting()
        y, p = self.begin((96/11, 0, amplitude*100, 66, 1, rho))
        self.run(y, p, 2, 14)
        self.partial(y, p, 2, q-14)
        self.monitor(y, p, 2, self.start)
        expected = self.start+self.work(y)
        before = self.true_energy(y, p, 0)
        prior.relay.vacuum(y, p)
        expected -= before-self.true_energy(y, p, 0)
        self.monitor(y, p, 0, expected)
        self.partial(y, p, 0, 16-q)
        for time in range(18, 23):
            self.run(y, p, 0, 2 if time == 18 else 1)
            self.monitor(y, p, 0, expected)
            self.transmit(y, p, rho, time)

    def simulate(self, details):
        self.far = 0.
        for sign in (1, -1):
            self.trial(sign)
        a, b = (self.data[r, 20, 32][0][0] for r in (1, -1))
        tests = {}
        changes = np.zeros(2, int)
        for k, (series, coeff) in self.data.items():
            classification = np.where((series-(a+b)/2)*(a-b) >= 0, 1, -1)
            changes += np.any(classification != classification[0], axis=0)
            tests[k] = (*series[0], *coeff, *classification[0])
        limits = np.max(np.abs(list(self.costs.values())), axis=0)[5:]
        if details:
            print(self.cells, "drift", self.drift, "edge", self.boundary, "far", self.far,
                  "balance, free, blocked", limits, "changed", changes,
                  "nominal gaps", a-b, flush=True)
        assert len(tests) == len(self.costs) == 80
        if self.boundary >= 1e-7:
            print("Missed planned |x|>=40 threshold", self.boundary, flush=True)
        # Check the edge of the continuum cone separately from
        # the original monitor, which intersects the cone.
        assert self.drift < 1e-5 and self.far < 1e-7
        assert max(limits[:4]) < 1e-8 and limits[-1] < 1e-10
        return tests, self.costs


def compare(name, columns, low, high, details):
    refinement = cross = 0.
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == ["rho", "T", "ticks", *columns.split()]
        for k, row in zip(sorted(high), reader, strict=True):
            assert tuple(map(int, row[:3])) == k
            for tag, old, new, value in zip(columns.split(), low[k], high[k], row[3:], strict=True):
                if tag.startswith("answer"):
                    assert old == new == int(value)
                else:
                    saved = int(value)/1e13
                    refinement = max(refinement, abs(old-new))
                    cross = max(cross, abs(new-saved))
    if details:
        print(name, "refinement", refinement, "cross", cross)
    assert max(refinement, cross) < 1e-8


def verify(details):
    low, first = Replay(16, 192).simulate(details)
    high, second = Replay(24, 256).simulate(details)
    compare("tests.csv", "energy momentum M K answerE answerP", low, high, details)
    compare("controls.csv", "incomingE incomingP work leftE leftP balanceE balanceP "
            "driftC driftV blocked", first, second, details)
    print("581 verified 80 receiver readouts and 80 energy, momentum and blocking controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
