"""A scheduled two-stage relay using the unmodified two-field equations."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source566.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"566-invariants"/"invariants.py"
SPEC = spec_from_file_location("source566", SOURCE)
inv = module_from_spec(SPEC)
SPEC.loader.exec_module(inv)
wave = inv.wave
LEFT = wave.SAMPLE <= -2
BASE = (0, 28, -4, 65, 72)
PAIR = (1, 30, -5, 68, 71)
KEY = "mode den a signal reference sigma rho q T"


def norm(y):
    return np.sqrt(np.sum(abs(y)**2)/8)


def clear_signal(y):
    y[0] = 1
    y[2] = 0


class Relay(inv.Invariants):
    def __init__(self, factor):
        super().__init__(factor)
        self.reset = {}
        self.first = {}
        self.leak = 0.
        self.micro_a = self.a*self.rate/1024
        self.micro_b = self.b*self.rate/1024
        self.direct = wave.wave_step(self.k, self.micro_a)
        self.backward = wave.wave_step(self.k, self.micro_b)

    def small_steps(self, y, g, count):
        a = self.micro_a/2
        c = (self.micro_a+self.micro_b)/2
        wave.kick(y, a, g)
        for j in range(count):
            if j:
                wave.kick(y, 2*a, g)
            wave.drift(y, self.direct)
            wave.kick(y, c, g)
            wave.drift(y, self.backward)
            wave.kick(y, c, g)
            wave.drift(y, self.direct)
        wave.kick(y, a, g)

    def monitor(self, y, g, expected):
        self.balance = max(self.balance, abs(self.energy(y, g)-expected)/self.initial)
        far = y[:, np.abs(self.x) >= 40]
        far[0] -= 1
        self.edge = max(self.edge, np.max(abs(far)))

    def receive(self, incoming, n, expected, g=2):
        # Import only v and its velocity. The receiver starts in the vacuum.
        y = np.zeros_like(incoming)
        y[1::2] = incoming[1::2]
        y[0] = 1
        self.monitor(y, g, expected)
        self.evolve(y, g, 2)
        self.monitor(y, g, expected)
        written = y[::2, ::self.stride].copy()
        work = self.work(y) if g else 0.
        removed = self.quantities(y)[0][0]
        y[1::2] = 0
        self.monitor(y, 0, expected+work-removed)
        self.evolve(y, 0, 2)
        self.monitor(y, 0, expected+work-removed)
        later = y[::2, ::self.stride].copy()
        profile = n*n*(1-abs(later[0, LEFT])**2)
        return written, later, profile, work, removed

    def clean(self, n, t):
        if (n, t) not in self.reset:
            blank = wave.launch(self.x, -1, n)
            cost = self.energy(blank, 0)
            self.evolve(blank, 0, t)
            self.reset[n, t] = self.receive(blank, n, cost)[2]
        return self.reset[n, t]

    def run_case(self, tag):
        mode, n, a, amp, ref, s, r, q = tag
        state = self.launch((n, a, amp, ref, s, r))
        self.initial = self.energy(state, 2)
        if mode:
            self.advance(state, 2, 103)
            self.small_steps(state, 2, q-103*128)
        else:
            self.evolve(state, 2, 16)
        self.monitor(state, 2, self.initial)
        values, _ = self.quantities(state)
        energy = values[0]
        ratios = values[:2]/abs(values[2])
        if mode and ((q == 15281) == (s == r)):
            assert tuple(np.floor(ratios*65536+.5)) == (154276, -137322)
        self.first[tag] = state[:, ::self.stride].copy()
        cost = self.work(state)
        old = self.energy(state, 0)-energy
        live = state.copy()
        clear_signal(state)
        goal = self.initial+cost-old
        self.monitor(state, 0, goal)
        if mode:
            for y in (state, live):
                self.small_steps(y, 0, 124*128-q)
                self.advance(y, 0, 36)
        for t in ([20] if mode else [18, 20, 22]):
            if not mode:
                self.evolve(state, 0, 2)
                self.evolve(live, 0, 2)
            self.monitor(state, 0, goal)
            self.monitor(live, 0, self.initial+cost)
            self.leak = max(self.leak, np.max(abs(live[1::2]-state[1::2]))*n)
            v = state[1::2, ::self.stride].copy()
            written, later, image, switch, discard = self.receive(state, n, goal)
            blocked = self.receive(state, n, goal, 0)[2]
            blank = self.clean(n, t)
            self.frames[tag+(t,)] = (ratios, v, written, later, image)
            self.controls[tag+(t,)] = (cost, old, switch, discard, norm(blank),
                                       norm(image-blank), norm(blocked))

    def image(self, key):
        return self.frames[key][-1]

    def collect(self):
        signs = (-1, 1)
        for n, a, amp, s, r in product((28, 56), (-4, 4), (65, 72), signs, signs):
            self.run_case((0, n, a, amp, 137-amp, s, r, 16384))
        for q, s, r in product((13624, 15281), signs, signs):
            self.run_case((*PAIR, s, r, q))

        same, opposite = [self.image(BASE+(1, r, 16384, 20)) for r in (1, -1)]
        direction = same/norm(same)-opposite/norm(opposite)
        direction /= norm(direction)
        tests = {}
        for key, (ratios, v, written, later, image) in self.frames.items():
            s, r, q, t = key[-4:]
            scale = key[1]**2
            other = self.frames[key[:6]+(-r, q, t)]
            carrier = scale*norm(abs(v[0, LEFT])**2-abs(other[1][0, LEFT])**2)
            write, after = scale*norm(written-other[2]), scale*norm(later-other[3])
            score = np.dot(direction, image)/(8*norm(image))
            tests[key] = (*ratios, carrier, write, after, norm(image-other[4]), score)
            mirror = key[:5]+(-s, -r, q, t)
            first = self.first[mirror[:-1]].copy()
            first[::2] = first[::2].conj()
            self.sign = max(self.sign, np.max(abs(first-self.first[key[:-1]])))
            _, vm, cm, dm, _ = self.frames[mirror]
            self.sign = max(self.sign, np.max(abs(v-vm))*key[1],
                            np.max(abs(written-cm))*scale, np.max(abs(later-dm))*scale)
        x, y, z, w = [self.image(PAIR+(1, r, q, 20))
                      for q in (15281, 13624) for r in (1, -1)]
        print("grid", self.size, "energy", self.balance, "edge", self.edge,
              "sign", self.sign, "leak", self.leak, "pair", norm(x-w),
              "timing", norm(x-z), norm(y-w), flush=True)
        assert self.balance < 1e-5 and max(self.edge, self.sign, self.leak) < 1e-7
        assert max(row[-1] for row in self.controls.values()) < 1e-7
        assert len(tests) == len(self.controls) == 104
        return tests, self.controls


def report(rows):
    for t in (18, 20, 22, 0):
        cases = [(k, v) for k, v in rows.items() if (k[0] == 1 if t == 0 else
                                                     k[0] == 0 and k[-1] == t)]
        held = [(k[5]*k[6], v[-1]) for k, v in cases if t != 20 or k[:5] != BASE]
        print("T", t, "minimum distances", [min(v[i] for k, v in cases) for i in range(2, 6)],
              "correct", sum((s >= 0) == (p == 1) for p, s in held), "of", len(held),
              "least signed score", min(p*s for p, s in held))


def save(name, labels, data):
    with (ROOT/name).open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(KEY.split()+labels.split())
        for key, values in sorted(data.items()):
            table.writerow((*key, *(round(v*1e8) for v in values)))
    print(name, len(data))


if __name__ == "__main__":
    coarse = Relay(1).collect()
    fine = Relay(2).collect()
    for low, high in zip(coarse, fine):
        gap = max(abs(a-b) for k in high for a, b in zip(low[k], high[k]))
        print("change", gap)
        assert gap < 1e-5
    assert all((coarse[0][k][-1] >= 0) == (v[-1] >= 0) for k, v in fine[0].items())
    report(fine[0])
    save("tests.csv", "A B carrier write after image projection", fine[0])
    save("controls.csv", "switch1 discard1 switch2 discard2 reset change blocked", fine[1])
