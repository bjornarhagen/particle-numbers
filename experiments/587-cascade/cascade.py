"""Five waves and four fixed masks. Fourier splitting, no interventions."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source570.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"570-corridor"/"corridor.py"
SPEC = spec_from_file_location("source570", SOURCE)
line = module_from_spec(SPEC)
SPEC.loader.exec_module(line)
wave = line.wave
X = np.arange(-768, 768)/8
TIMES = (0, 20, 36, 48, 60, 76)
BASE = (20, 0, 66, 71)
HEADER = "mode den a signal reference rho "


def launches():
    for sign in (-1, 1):
        for setting in (BASE, (28, 0, 66, 71), (20, 3, 71, 66)):
            yield (0, *setting, sign)
        for mode in (1, 5):
            yield (mode, *BASE, sign)
    for mode in (2, 3, 4):
        yield (mode, *BASE, 1)


def integral(y, stride=1):
    z = np.asarray(y)[::stride]
    if len(z) == 1:
        return 0*z[0]
    assert len(z) % 2
    return (z[0]+z[-1]+4*z[1:-1:2].sum(axis=0)+2*z[2:-1:2].sum(axis=0))*stride/24


def activity(history):
    return np.array([integral(np.sum(z*z, axis=1)/8) for z in history])


class Chain(line.Corridor):
    def __init__(self, factor):
        super().__init__(factor)
        self.dx = 1/(8*factor)
        self.size = 192*8*factor
        self.x = np.arange(-self.size//2, self.size//2)*self.dx
        self.k = 2*np.pi*np.fft.fftfreq(self.size, self.dx)
        self.long = wave.wave_step(self.k, self.a)
        self.reverse = wave.wave_step(self.k, self.b)
        self.edge_mask = abs(self.x) >= 94
        self.window, self.window_dx = wave.bump((self.x+38)/3)
        self.window_dx /= 3
        self.budgets = np.zeros(2)
        self.quadrature = np.zeros(2)
        self.areas = [abs(X+22) <= 8, abs(X+38) <= 6, abs(X+52) <= 6]
        self.centers = [int(np.argmin(abs(X+x))) for x in (22, 38, 52)]
        assert np.array_equal(self.x[::self.stride], X)

    def prepare(self, key):
        mode, n, shift, amp, ref, rho = key
        u, v, p, q = self.launch((n, shift, amp, ref, 1, rho))
        z = np.zeros((10, self.size), complex)
        z[0], z[1], z[5], z[6] = u, v, p, q
        z[2:5] = 1.
        gain = .5 if mode == 5 else .75
        masks, derivatives = [], []
        for j, (x, scale, weight) in enumerate(((0, 1, 2), (22, 1, 2),
                                                  (38, 4/3, gain), (52, 4/3, gain)), 1):
            f, df = wave.bump(scale*(self.x+x))
            masks.append(f*weight*(mode != j))
            derivatives.append(df*scale*weight*(mode != j))
        self.masks = np.array(masks)
        self.derivatives = np.array(derivatives)
        assert np.max(np.count_nonzero(self.masks, axis=0)) == 1
        return z

    def force(self, y, step):
        u, v, c, d, e = y[:5]
        g, h, r, s = self.masks
        a, b, i, j, k = 1-abs(u)**2, abs(v)**2, 1-abs(c)**2, 1-abs(d)**2, 1-abs(e)**2
        y[5] += step*(a-g*b)*u
        y[6] += step*(g*a+h*i-1-16*b)*v
        y[7] += step*(i-h*b-r*j)*c
        y[8] += step*(j-r*i-s*k)*d
        y[9] += step*(k-s*j)*e

    def advance(self, y):
        self.force(y, self.a/2)
        for tick in range(self.rate//8):
            if tick:
                self.force(y, self.a)
            for j, (co, si, vel) in enumerate((self.long, self.reverse, self.long)):
                if j:
                    self.force(y, (self.a+self.b)/2)
                hat = np.fft.fft(y)
                field, speed = hat[:5], hat[5:]
                rotated = np.empty_like(hat)
                rotated[:5] = co*field+si*speed
                rotated[5:] = vel*field+co*speed
                y[:] = np.fft.ifft(rotated)
        self.force(y, self.a/2)

    def ledger(self, y):
        density = abs(y[:5])**2
        a, b, c, d, e = 1-density
        b = density[1]
        products = np.array([a*b, c*b, c*d, d*e])/2
        link = -np.sum(self.masks*products, axis=0)
        source = np.sum(self.derivatives*products)
        grad = np.fft.ifft(1j*self.k*np.fft.fft(y[:5]))
        momentum = -np.sum((grad*y[5:].conj()).real, axis=0)
        free = (abs(grad)**2+abs(y[5:])**2)/2+(1-density)**2/4
        free[1] = (abs(grad[1])**2+abs(y[6])**2+b)/2+4*b*b
        local = np.dot(self.window, free.sum(axis=0)+link)
        state = self.dx*np.array([*free.sum(axis=1), link.sum(), momentum.sum(), local])
        rates = self.dx*np.array([source, np.dot(self.window_dx, momentum)])
        return state, rates

    def trial(self, key):
        mode, n = key[:2]
        y = self.prepare(key)
        flows = []
        history = [[] for _ in self.areas]
        early = center = blocked = 0.
        for tick in range(8*TIMES[-1]+1):
            if tick:
                self.advance(y)
            now = tick/8
            state, flow = self.ledger(y)
            flows.append(flow)
            if tick == 0:
                total = np.sum(state[:6])
                initial = state[6:]
            self.balance = max(self.balance, abs(np.sum(state[:6])/total-1))
            if now in TIMES:
                exchange = integral(flows)
                self.budgets = np.maximum(self.budgets, abs(state[6:]-initial-exchange))
                self.quadrature = np.maximum(self.quadrature, abs(exchange-integral(flows, 2)))
                self.frames[key+(int(now),)] = (*state[:7], exchange[0], state[7], exchange[1])
            far = y[:, self.edge_mask]
            far[[0, 2, 3, 4]] -= 1
            self.edge = max(self.edge, np.max(abs(far)))
            deficit = n*n*(1-abs(y[2:5, ::self.stride])**2)
            for j, image in enumerate(deficit):
                history[j].append(image[self.areas[j]])
                if now <= (15, 33, 47)[j]:
                    early = max(early, np.max(abs(image)))
                if now <= (23, 39, 53)[j]:
                    center = max(center, abs(image[self.centers[j]]))
            if mode in (2, 3, 4):
                blocked = max(blocked, np.max(abs(deficit[mode-2:])))
        fields = [np.array(samples) for samples in history]
        self.controls[key] = fields, activity(fields), early, center, blocked

    def collect(self):
        for key in launches():
            self.trial(key)
        same, other = (self.controls[(0, *BASE, r)][1] for r in (1, -1))
        summary = {}
        for key, (hist, scores, early, center, blocked) in self.controls.items():
            paired = self.controls.get(key[:-1]+(-key[-1],))
            contrast = np.zeros(3)
            if paired:
                diff = [x-y for x, y in zip(hist, paired[0], strict=True)]
                contrast = np.sqrt(activity(diff))
                if key[0] == 1:
                    self.blocked = max(self.blocked, max(np.max(abs(x)) for x in diff))
            answers = np.where(abs(scores-same) <= abs(scores-other), 1, -1)
            if key[0] in (1, 2, 3, 4):
                answers[:] = 0
            summary[key] = (*scores, *contrast, *answers, early, center, blocked)
            self.blocked = max(self.blocked, blocked)
        premature = np.max([v[-3:-1] for v in summary.values()], axis=0)
        print(self.size, "drift", self.balance, "boundaries", self.edge, "block", self.blocked,
              "balances", self.budgets, "quadrature", self.quadrature, "early", premature,
              flush=True)
        assert self.edge < 1e-7
        assert max(self.balance, self.blocked, *self.budgets, *premature) < 1e-5
        assert len(self.frames) == 78 and len(summary) == 13
        return self.frames, summary


def save(name, columns, rows, exact=()):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow((HEADER+columns).split())
        for key, values in sorted(rows.items()):
            writer.writerow((*key, *(v if j in exact else round(1e10*v)
                                     for j, v in enumerate(values))))
    print(name, len(rows))


if __name__ == "__main__":
    low, high = Chain(1).collect(), Chain(2).collect()
    for a, b in zip(low, high):
        largest = max((abs(x-y)/max(1., abs(y)), k, i, x, y)
                      for k in b for i, (x, y) in enumerate(zip(a[k], b[k], strict=True)))
        print("refinement", largest)
        assert largest[0] < 1e-5
    save("tests.csv", "t u v C D E links P impulse local flux", high[0])
    save("controls.csv", "AC AD AE JC JD JE ansC ansD ansE early center blocked",
         high[1], (6, 7, 8))
