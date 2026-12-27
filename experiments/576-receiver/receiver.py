"""Read a 574 pair with the same 567 relay schedule on both inputs."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source567.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"567-relay"/"relay.py"
SPEC = spec_from_file_location("source567", SOURCE)
relay = module_from_spec(SPEC)
SPEC.loader.exec_module(relay)
wave = relay.wave
N = 96/11
OFFSETS = range(-2, 3)


def parameters():
    path = ROOT/"574-tests.csv"
    if not path.exists():
        path = ROOT.parent/"574-coincidence"/"tests.csv"
    with path.open(newline="") as f:
        row = list(csv.DictReader(f))[-1]
    assert row["stage"] == "1"
    return int(row["alpha"])/1e12, int(row["q"])/1e12


class Receiver(relay.Relay):
    def move(self, y, g, duration, rate):
        count = int(duration*rate)
        for steps, dt in ((count, 1/rate), (1, duration-count/rate)):
            if not steps or not dt:
                continue
            a, b = self.a*self.rate*dt, self.b*self.rate*dt
            forward, reverse = wave.wave_step(self.k, a), wave.wave_step(self.k, b)
            wave.kick(y, a/2, g)
            for i in range(steps):
                if i:
                    wave.kick(y, a, g)
                wave.drift(y, forward)
                wave.kick(y, (a+b)/2, g)
                wave.drift(y, reverse)
                wave.kick(y, (a+b)/2, g)
                wave.drift(y, forward)
            wave.kick(y, a/2, g)

    def transfer(self, y, g, goal):
        z = y.copy()
        relay.clear_signal(z)
        self.move(z, g, 2, 2*self.rate)
        self.monitor(z, g, goal)
        goal += self.work(z) if g else 0.
        goal -= self.quantities(z)[0][0]
        z[1::2] = 0
        records = []
        for j in OFFSETS:
            self.move(z, 0, 1.75 if j == -2 else .125, 2*self.rate)
            self.monitor(z, 0, goal)
            records.append(z[::2, ::self.stride].copy())
        return np.array(records)

    def read(self, y):
        raw = self.quantities(y)[0]
        return np.array([*list(raw[:2]/abs(raw[2])), raw[2]])

    def trial(self, alpha, q, s, r):
        y = self.launch((N, 0, alpha*100, 66, s, r))
        self.initial = self.energy(y, 2)
        self.move(y, 2, 14, 2*self.rate)
        self.move(y, 2, q-14, 512)
        self.monitor(y, 2, self.initial)
        before = self.read(y)
        goal = self.initial+self.work(y)
        detector = self.quantities(y)[0][0]
        goal -= self.energy(y, 0)-detector
        relay.clear_signal(y)
        self.move(y, 0, 16-q, 512)
        for k in OFFSETS:
            self.move(y, 0, 3.75 if k == -2 else .125, 2*self.rate)
            self.monitor(y, 0, goal)
            now = self.read(y)
            blocked = self.transfer(y, 0, goal)
            error = np.max(abs(abs(blocked[:, 0])**2-1))
            self.controls[s, r, k] = (before, now, error)
            for j, state in zip(OFFSETS, self.transfer(y, 2, goal)):
                self.frames[s, r, k, j] = (state, abs(state[0, relay.LEFT])**2)

    def collect(self):
        alpha, q = parameters()
        for s, r in product((-1, 1), repeat=2):
            self.trial(alpha, q, s, r)
        same, other = [self.frames[1, r, 0, 0][1] for r in (1, -1)]
        site = int(np.argmax(abs(same-other)))
        tests, controls = {}, {}
        for key, (state, image) in self.frames.items():
            s, r, k, j = key
            pair, second = self.frames[s, -r, k, j]
            mirror = self.frames[-s, -r, k, j][0]
            self.sign = max(self.sign, np.max(abs(state-mirror)))
            margins, answers = [], []
            for i in (317, site):
                direction = 1 if same[i] >= other[i] else -1
                score = direction*(image[i]-(same[i]+other[i])/2)
                margins.append(s*r*score)
                answers.append(1 if abs(image[i]-same[i]) <= abs(image[i]-other[i]) else -1)
            tests[key] = (relay.norm(image-second), relay.norm(state-pair),
                          image[317], site, image[site], *margins, *answers)
        for (s, r, k), (before, now, blocked) in self.controls.items():
            earlier, later, _ = self.controls[s, -r, k]
            controls[s, r, k] = (*before, np.linalg.norm(before[:2]-earlier[:2]),
                                 np.linalg.norm(now[:2]-later[:2]), blocked)
        print(self.size, "drift", self.balance, "edge", self.edge, "sign", self.sign,
              "gaps", max(v[3] for v in controls.values()), max(v[4] for v in controls.values()),
              "blocked", max(v[5] for v in controls.values()), flush=True)
        assert self.balance < 1e-5 and max(self.edge, self.sign) < 1e-7
        assert max(v[5] for v in controls.values()) < 1e-7
        return tests, controls


def save(name, labels, data, scale, integers):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(labels.split())
        for k, v in sorted(data.items()):
            out.writerow((*k, *(x if i in integers else round(x*scale) for i, x in enumerate(v))))
    print(name, len(data))


if __name__ == "__main__":
    low, high = Receiver(1).collect(), Receiver(2).collect()
    for a, b in zip(low, high):
        change = max(abs(v-w) for k in b for v, w in zip(a[k], b[k]))
        print("refinement", change)
        assert change < 1e-6
    tests, controls = high
    print("nominal", tests[1, 1, 0, 0], tests[1, -1, 0, 0])
    print("min distances", [min(v[i] for v in tests.values()) for i in (0, 1)])
    for i in (0, 1):
        print(i, "correct", sum(k[0]*k[1] == v[i+7] for k, v in tests.items()),
              "worst margin", min(v[i+5] for v in tests.values()))
    assert len(tests) == 100 and len(controls) == 20
    save("tests.csv", "sigma rho k j image state fixed site best margin1 margin2 answer1 answer2",
         tests, 1e9, (3, 7, 8))
    save("controls.csv", "sigma rho k A B Q gap later blocked", controls, 1e12, ())
