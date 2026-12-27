"""Follow both free fields after the second contact. Fourier splitting."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source576.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"576-receiver"/"receiver.py"
SPEC = spec_from_file_location("source576", SOURCE)
prior = module_from_spec(SPEC)
SPEC.loader.exec_module(prior)
TIMES = range(18, 23)
TICKS = (1, 2, 4, 8, 16, 32, 48, 64)
KEY = "rho T ticks "


class Output(prior.Receiver):
    def monitor(self, y, g, expected):
        super().monitor(y, g, expected)
        far = y[:, abs(self.x) >= 46]
        far[0] -= 1
        self.far = max(self.far, np.max(abs(far)))

    def receiver(self, y):
        c, p = y[::2]
        grad = np.fft.ifft(1j*self.k*np.fft.fft(c))
        energy = .5*(abs(grad)**2+abs(p)**2)+.25*(1-abs(c)**2)**2
        return self.dx*np.array([np.sum(energy), -np.vdot(p, grad).real])

    def coefficients(self, y):
        v, w = y[1::2]
        intensity = abs(v)**2
        dt = 2*(v.conj()*w).real
        dx = np.fft.ifft(1j*self.k*np.fft.fft(intensity)).real
        return self.dx*np.array([2*np.dot(intensity, intensity), -np.dot(dt, dx)/3])

    def release(self, key, y, blank, incoming, coeff):
        z = y.copy()
        work = self.work(z)
        c = self.receiver(z)
        v = self.quantities(z)[0][:2]
        residual = c+v-incoming-[work, 0.]
        blocked = np.max(abs(self.receiver(blank)))
        drift = np.zeros(2)
        history = [c]
        for _ in range(3):
            self.move(z, 0, 1, 2*self.rate)
            self.monitor(z, 0, incoming[0]+work)
            now = self.receiver(z)
            left = self.quantities(z)[0][:2]
            history.append(now)
            drift = np.maximum(drift, [np.max(abs(c-now)), np.max(abs(v-left))])
        self.frames[key] = np.array(history), coeff
        self.controls[key] = (*incoming, work, *v, *residual, *drift, blocked)

    def contact(self, rho, time, state):
        # Carry over only v and v_t. Set both branches to a fresh vacuum.
        y = np.zeros_like(state)
        y[0] = 1
        y[1::2] = state[1::2]
        blank = y.copy()
        incoming = self.quantities(y)[0][:2]
        coeff = self.coefficients(y)
        start = 0
        for ticks in TICKS:
            for z, coupling in ((y, 2), (blank, 0)):
                self.move(z, coupling, (ticks-start)/16, 2*self.rate)
                self.monitor(z, coupling, incoming[0])
            start = ticks
            self.release((rho, time, ticks), y, blank, incoming, coeff)

    def trial(self, rho, alpha, q):
        y = self.launch((prior.N, 0, 100*alpha, 66, 1, rho))
        self.initial = self.energy(y, 2)
        self.move(y, 2, 14, 2*self.rate)
        self.move(y, 2, q-14, 512)
        self.monitor(y, 2, self.initial)
        work = self.work(y)
        removed = self.receiver(y)[0]
        goal = self.initial+work-removed
        prior.relay.clear_signal(y)
        self.monitor(y, 0, goal)
        print(rho, "first switch, discarded, retained", work, removed, goal)
        self.move(y, 0, 16-q, 512)
        previous = 16
        for time in TIMES:
            self.move(y, 0, time-previous, 2*self.rate)
            self.monitor(y, 0, goal)
            self.contact(rho, time, y)
            previous = time

    def collect(self):
        self.far = 0.
        for sign in (-1, 1):
            self.trial(sign, *prior.parameters())
        same, other = (self.frames[r, 20, 32][0][0] for r in (1, -1))
        tests = {}
        changed = np.zeros(2, int)
        for k, (history, coeff) in self.frames.items():
            signs = np.where(abs(history-same) <= abs(history-other), 1, -1)
            changed += np.any(signs[1:] != signs[0], axis=0)
            tests[k] = (*history[0], *coeff, *signs[0])
        limits = np.max(abs(np.array(list(self.controls.values()))[:, 5:]), axis=0)
        print(self.size, "relative drift", self.balance, "edge", self.edge, "far", self.far,
              "balanceE,P driftC,V blocked", limits, "changed", changed, flush=True)
        assert len(tests) == len(self.controls) == 80
        if self.edge >= 1e-7:
            print("Missed planned |x|>=40 threshold", self.edge, flush=True)
        # Latest time 29, initial support radius 17. The original
        # monitor reaches inside that cone. Also test the front.
        assert self.balance < 1e-5 and self.far < 1e-7
        assert max(limits[:4]) < 1e-8 and limits[-1] < 1e-10
        return tests, self.controls


def report(tests, controls):
    for time in TIMES:
        print("time", time, "h=2")
        for r in (1, -1):
            row = controls[r, time, 32]
            e, p = tests[r, time, 32][:2]
            print(r, "Ec Pc W W-Ec", e, p, row[2], row[2]-e)
    for i in (0, 1):
        def difference(t, ticks):
            return tests[1, t, ticks][i]-tests[-1, t, ticks][i]

        d = difference(20, 32)
        gap = max(abs(controls[1, t, 32][i]-controls[-1, t, 32][i]) for t in TIMES)
        print("E" if i == 0 else "P", "incoming gap", gap, "calibration gap", d)
        for fixed in (True, False):
            subset = [(t, k) for t in TIMES for k in TICKS
                      if (k == 32) == fixed and (t, k) != (20, 32)]
            hits = sum(tests[r, t, k][4+i] == r for t, k in subset for r in (-1, 1))
            reversals = [(t, k) for t, k in subset if difference(t, k)*d < 0]
            print("fixed h=2", fixed, "correct", hits, "/", 2*len(subset), "reversals", reversals)
        for ticks in (1, 2, 4):
            group = [(v, controls[key]) for key, v in tests.items() if key[2] == ticks]
            power = (ticks/16)**(2+2*i)
            errors = [abs(v[i]/power/v[i+2]-1) for v, _ in group if v[i+2]]
            print("ticks", ticks, "max relative", max(errors), "within 20%",
                  sum(e <= .2 for e in errors), "/", len(errors))
            if i == 0:
                print("work relative", max(abs(w[2]/power/v[2]-1) for v, w in group))


def save(name, header, rows, exact=()):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow((KEY+header).split())
        for key, values in sorted(rows.items()):
            writer.writerow((*key, *(v if i in exact else round(v*1e13)
                                     for i, v in enumerate(values))))
    print(name, len(rows))


if __name__ == "__main__":
    coarse, fine = Output(1).collect(), Output(2).collect()
    for a, b in zip(coarse, fine):
        change = max(abs(x-y) for k in b for x, y in zip(a[k], b[k], strict=True))
        print("refinement", change)
        assert change < 1e-8
    tests, controls = fine
    report(tests, controls)
    save("tests.csv", "energy momentum M K answerE answerP", tests, (4, 5))
    save("controls.csv", "incomingE incomingP work leftE leftP "
         "balanceE balanceP driftC driftV blocked", controls)
