"""Independent replay on scaled carrier fields with finite differences."""

import argparse
import csv
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay566.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"566-invariants"/"check.py"
SPEC = spec_from_file_location("replay566", SOURCE)
prior = module_from_spec(SPEC)
SPEC.loader.exec_module(prior)
fd = prior.fd
BASE = (0, 28, -4, 65, 72)
CHALLENGE = (1, 30, -5, 68, 71)


def length(d):
    return np.sqrt(np.vdot(d, d).real/8)


def vacuum(y, p):
    y[0] = 1
    p[0] = 0


class Replay(prior.Flux):
    def __init__(self, cells, rate):
        super().__init__(cells, rate)
        self.fresh = {}
        self.costs = {}
        self.leak = 0.

    def monitor(self, y, p, g, expected):
        current = self.true_energy(y, p, g)
        self.drift = max(self.drift, abs(current-expected)/self.start)
        edge = y[:, self.edge]
        edge[0] -= 1
        self.boundary = max(self.boundary, np.max(abs(edge)), np.max(abs(p[:, self.edge])))

    def small(self, y, p, g, count):
        old = self.rate
        self.rate = 1024
        self.advance(y, p, g, Fraction(count, 128))
        self.rate = old

    def work(self, y):
        return np.dot(1-fd.size2(y[0]), fd.size2(y[1]))*self.b**2/self.cells

    def receiver(self, y, p, expected, coupling):
        # Isolate the receiver explicitly even when the old signal
        # plane in the incoming arrays happens to be in the vacuum.
        z, w = y.copy(), p.copy()
        vacuum(z, w)
        self.monitor(z, w, coupling, expected)
        self.run(z, w, coupling, 2)
        self.monitor(z, w, coupling, expected)
        write = np.array([z[0, ::self.sample], w[0, ::self.sample]])
        jump = self.work(z) if coupling else 0.
        before = self.true_energy(z, w, 0)
        z[1] = 0
        w[1] = 0
        discard = before-self.true_energy(z, w, 0)
        self.monitor(z, w, 0, expected+jump-discard)
        self.run(z, w, 0, 2)
        self.monitor(z, w, 0, expected+jump-discard)
        final = np.array([z[0, ::self.sample], w[0, ::self.sample]])
        image = (1-fd.size2(final[0, fd.L]))/self.b**2
        return write, final, image, jump, discard

    def independent(self, n, t):
        if (n, t) not in self.fresh:
            y, p = fd.incident(self.x, 3, 1.)
            expected = self.true_energy(y, p, 0)
            self.run(y, p, 0, t)
            self.fresh[n, t] = self.receiver(y, p, expected, 2)[2]
        return self.fresh[n, t]

    def launch(self, key):
        mode, n, a, amp, ref, s, r, q = key
        y, p = self.begin((n, a, amp, ref, s, r))
        if mode == 0:
            self.run(y, p, 2, 16)
        else:
            self.advance(y, p, 2, 103)
            self.small(y, p, 2, q-13184)
        self.monitor(y, p, 2, self.start)
        amounts = self.values(y, p)[0]
        ratio = amounts[:2]/abs(amounts[2])
        if mode and ((s*r, q) in ((1, 15281), (-1, 13624))):
            assert [int(np.floor(x*2**16+.5)) for x in ratio] == [154276, -137322]
        initial = np.array([*y[:, ::self.sample], *p[:, ::self.sample]])
        jump = self.work(y)
        expected = self.true_energy(y, p, 0)
        live, speed = y.copy(), p.copy()
        vacuum(y, p)
        discard = expected-self.true_energy(y, p, 0)
        target = self.start+jump-discard
        self.monitor(y, p, 0, target)
        if mode:
            for z, w in ((y, p), (live, speed)):
                self.small(z, w, 0, 15872-q)
                self.advance(z, w, 0, 36)
        for t in ((20,) if mode else (18, 20, 22)):
            if not mode:
                self.run(y, p, 0, 2)
                self.run(live, speed, 0, 2)
            self.monitor(y, p, 0, target)
            self.monitor(live, speed, 0, self.start+jump)
            self.leak = max(self.leak, np.max(abs(y[1]-live[1])), np.max(abs(p[1]-speed[1])))
            probe = np.array([y[1, ::self.sample], p[1, ::self.sample]])
            write, end, image, work, lost = self.receiver(y, p, target, 2)
            clean = self.independent(n, t)
            blocked = self.receiver(y, p, target, 0)[2]
            self.data[key+(t,)] = (ratio, initial, probe, write, end, image)
            self.costs[key+(t,)] = (jump, discard, work, lost, length(clean),
                                    length(clean-image), length(blocked))

    def summarize(self, details):
        for params in product((28, 56), (-4, 4), (65, 72), (-1, 1), (-1, 1)):
            n, a, amp, s, r = params
            self.launch((0, n, a, amp, 137-amp, s, r, 16384))
        for s, r, q in product((-1, 1), (-1, 1), (13624, 15281)):
            self.launch((*CHALLENGE, s, r, q))

        def template(r):
            profile = self.data[BASE+(1, r, 16384, 20)][-1]
            return profile/length(profile)

        same, opposite = template(1), template(-1)
        tests = {}
        for key, value in self.data.items():
            ratio, initial, v, write, end, image = value
            s, r, q, t = key[-4:]
            n2 = key[1]**2
            mirror = self.data[key[:5]+(-s, -r, q, t)]
            other = self.data[key[:6]+(-r, q, t)]
            first = mirror[1].copy()
            first[::2] = first[::2].conj()
            self.symmetry = max(self.symmetry, np.max(abs(initial-first)),
                                np.max(abs(v-mirror[2])), np.max(abs(write-mirror[3]))*n2,
                                np.max(abs(end-mirror[4]))*n2, abs(self.costs[key][-1]))
            strength = length(fd.size2(v[0, fd.L])-fd.size2(other[2][0, fd.L]))
            z = image/length(image)
            score = (length(z-opposite)**2-length(z-same)**2)/(2*length(same-opposite))
            tests[key] = (*ratio, strength, length(write-other[3])*n2,
                          length(end-other[4])*n2, length(image-other[5]), score)
        if details:
            matched = self.data[CHALLENGE+(1, 1, 15281, 20)][-1]
            opposite = self.data[CHALLENGE+(1, -1, 13624, 20)][-1]
            timing = [length(self.data[CHALLENGE+(1, r, 15281, 20)][-1]
                             -self.data[CHALLENGE+(1, r, 13624, 20)][-1]) for r in (1, -1)]
            print(self.cells, self.rate, "energy", self.drift, "edge", self.boundary,
                  "symmetry", self.symmetry, "leak", self.leak,
                  "pair", length(matched-opposite), "timing", timing, flush=True)
            for t in (18, 20, 22, None):
                group = [(k, v) for k, v in tests.items()
                         if (k[0] == 1 if t is None else k[0] == 0 and k[-1] == t)]
                held = [(k, v) for k, v in group if t != 20 or k[:5] != BASE]
                print(t, "minimum", [min(v[i] for k, v in group) for i in range(2, 6)],
                      "correct", sum((k[5] == k[6]) == (v[-1] >= 0) for k, v in held),
                      "of", len(held))
        assert self.drift < 1e-5 and max(self.boundary, self.leak, self.symmetry) < 1e-7
        assert len(tests) == len(self.costs) == 104
        return tests, self.costs


def compare(name, header, low, high, details):
    fields = "mode den a signal reference sigma rho q T "+header
    change = discrepancy = 0.
    with (HERE/name).open(newline="") as handle:
        rows = csv.reader(handle)
        assert next(rows) == fields.split()
        for key, row in zip(sorted(high), rows, strict=True):
            assert tuple(map(int, row[:9])) == key
            recorded = [int(x)*1e-8 for x in row[9:]]
            for a, b, c in zip(low[key], high[key], recorded, strict=True):
                change = max(change, abs(a-b))
                discrepancy = max(discrepancy, abs(b-c))
            if name == "tests.csv":
                def labels(v):
                    return v[-1] >= 0, *(x > .001 for x in v[2:6])
                assert labels(low[key]) == labels(high[key]) == labels(recorded)
    if details:
        print(name, "refinement", change, "cross", discrepancy)
    assert max(change, discrepancy) < 1e-5


def verify(details):
    low, controls = Replay(16, 128).summarize(details)
    high, other = Replay(24, 256).summarize(details)
    compare("tests.csv", "A B carrier write after image projection", low, high, details)
    compare("controls.csv", "switch1 discard1 switch2 discard2 reset change blocked",
            controls, other, details)
    print("567 verified 104 relay trials and 104 controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
