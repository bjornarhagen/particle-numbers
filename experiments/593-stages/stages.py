"""Longer static chain, including the analytic weak-input limit."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source587.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"587-cascade"/"cascade.py"
SPEC = spec_from_file_location("source587", SOURCE)
base = module_from_spec(SPEC)
SPEC.loader.exec_module(base)
wave = base.wave
TIMES = (36, 48, 60, 76, 96, 116, 136)
CENTERS = (22, 38, 52, 66, 80)
DEN = (20, 20, 28, 20, 0)
X = np.arange(-1280, 1280)/8
AREAS = [abs(X+c) <= (8 if i == 0 else 6) for i, c in enumerate(CENTERS)]


def reference():
    source = ROOT/"587-controls.csv"
    if not source.exists():
        source = ROOT.parent/"587-cascade"/"controls.csv"
    with source.open(newline="") as stream:
        return {int(row[5]): np.array(row[6:12], float)/1e10
                for row in list(csv.reader(stream))[1:] if row[:5] == "0 20 0 66 71".split()}


def bands(samples):
    count = len(samples)
    power = np.sum(abs(np.fft.rfft(samples, axis=0))**2, axis=1)/(64*count)
    power[1:-1] *= 2
    low = 2*np.pi*np.fft.rfftfreq(count, 1/8) <= np.sqrt(2)
    total = np.sum(samples**2)/64
    assert abs(np.sum(power)-total) < 1e-8*max(1., total)
    return np.sum(power[low]), np.sum(power[~low])


def local(pair, n, tick, same, other):
    direction = 1 if same >= other else -1
    nominal = pair[:, tick]
    choices = np.where(abs(nominal-same) <= abs(nominal-other), 1, -1)
    threshold = (same+other)/2
    margins = [min((x*g-threshold)*direction*sign for x in row[tick-1:tick+2]
                   for g in (.98, 1.02)) for row, sign in zip(pair, (1, -1))]
    raw = abs(pair[0]-pair[1])/n**2 if n else np.zeros(pair.shape[1])
    valid = np.flatnonzero(raw > 2e-6)
    first, last = (valid[0], valid[-1]) if len(valid) else (-1, -1)
    return (tick, *nominal, *choices, *margins, first, last, len(valid), np.sum(raw > 2e-5))


class Chain(base.Chain):
    def __init__(self, level):
        super().__init__(level)
        self.size = 320*8*level
        self.x = np.arange(-self.size//2, self.size//2)*self.dx
        self.k = 2*np.pi*np.fft.rfftfreq(self.size, self.dx)
        self.long = wave.wave_step(self.k, self.a)
        self.reverse = wave.wave_step(self.k, self.b)
        self.edge_mask = abs(self.x) >= 155
        self.sites = {}
        assert np.array_equal(self.x[::level], X)

    def prepare(self, case, rho):
        self.scale = DEN[case]**-2 if DEN[case] else 0.
        shift, amp, ref = (3, 71, 66) if case == 3 else (0, 66, 71)
        u, w, p, q = self.launch((1, shift, amp, ref, 1, rho))
        y = np.zeros((18, self.size))
        y[:4] = u.real, u.imag, w.real, w.imag
        y[9:13] = p.real, p.imag, q.real, q.imag
        self.g = 2*wave.bump(self.x)[0]
        self.h = 2*wave.bump(self.x+22)[0]
        self.links = np.array([.75*wave.bump((self.x+x)*(4/3))[0]*(case != 0 or x <= 52)
                               for x in CENTERS[1:]])
        return y

    def force(self, y, dt):
        # W=v/b, Z=(receiver-1)/b². Variables remain regular at b=0.
        u, v, w, z = y[:4]
        a, s = 1-u*u-v*v, w*w+z*z
        receivers = y[4:9]
        delta = self.scale*receivers
        deficit = -receivers*(2+delta)
        y[9:11] += dt*(a-self.g*self.scale*s)*y[:2]
        y[11:13] += dt*(self.g*a-1+self.scale*(self.h*deficit[0]-16*s))*y[2:4]
        drive = deficit.copy()
        drive[0] -= self.h*s
        drive[1:] -= self.links*deficit[:-1]
        drive[:-1] -= self.links*deficit[1:]
        y[13:] += dt*drive*(1+delta)

    def advance(self, y):
        self.force(y, self.a/2)
        for tick in range(self.rate//8):
            if tick:
                self.force(y, self.a)
            for j, (co, si, vel) in enumerate((self.long, self.reverse, self.long)):
                if j:
                    self.force(y, (self.a+self.b)/2)
                z = np.fft.rfft(y)
                new = np.empty_like(z)
                new[:9] = co*z[:9]+si*z[9:]
                new[9:] = vel*z[:9]+co*z[9:]
                y[:] = np.fft.irfft(new)
        self.force(y, self.a/2)

    def quantities(self, y):
        grad = np.fft.irfft(1j*self.k*np.fft.rfft(y[:9]))
        kinetic = (grad**2+y[9:]**2)/2
        a, s = 1-y[0]**2-y[1]**2, y[2]**2+y[3]**2
        i = -y[4:9]*(2+self.scale*y[4:9])
        eu = np.sum(kinetic[:2])+np.sum(a*a)/4
        ev = np.sum(kinetic[2:4])+np.sum(s*(.5+4*self.scale*s-.5*self.g*a))
        er = np.sum(kinetic[4:]+.25*i*i, axis=1)
        coupling = np.sum(self.links*i[1:]*i[:-1])+np.sum(self.h*s*i[0])
        total = eu+self.scale*ev+self.scale**2*(er.sum()-.5*coupling)
        return self.dx*total, self.dx*er

    def trial(self, case, rho):
        y = self.prepare(case, rho)
        fields = [np.empty((1089, np.sum(mask))) for mask in AREAS]
        energies = {}
        for t in range(1089):
            if t:
                self.advance(y)
            small = y[4:9, ::self.stride]
            deficit = -small*(2+self.scale*small)
            for j, mask in enumerate(AREAS):
                fields[j][t] = deficit[j, mask]
            if t % 8 == 0:
                total, free = self.quantities(y)
                if t == 0:
                    initial = total
                self.balance = max(self.balance, abs(total/initial-1))
                tail = y[:, self.edge_mask]
                tail[0] -= 1
                self.edge = max(self.edge, np.max(abs(tail)))
                if t//8 in TIMES:
                    energies[t//8] = free
        return fields, energies

    def paired(self, case):
        data = {r: self.trial(case, r) for r in (1, -1)}
        for j in range(5):
            pair = np.array([data[r][0][j][:, data[r][0][j].shape[1]//2] for r in (1, -1)])
            self.sites[case, j] = pair
            difference = data[1][0][j]-data[-1][0][j]
            contrast = np.sum(difference**2, axis=1)/8
            for r in (1, -1):
                fields, energy = data[r]
                profile = fields[j]
                sums = np.sum(profile**2, axis=1)/8
                for t in TIMES:
                    end = 8*t
                    tail = slice(end-96, end+1)
                    self.frames[case, r, j, t] = (
                        base.integral(sums[:end+1]), np.sqrt(base.integral(contrast[:end+1])),
                        base.integral(sums[tail]), np.sqrt(base.integral(contrast[tail])),
                        *bands(profile[:end]), energy[t][j])

    def collect(self):
        for case in range(5):
            self.paired(case)
            print(self.size, "case", case, "drift", self.balance, "edge", self.edge, flush=True)
        for j in range(5):
            same, other = self.sites[1, j]
            tick = 1+int(np.argmax(abs(same[1:-1]-other[1:-1])))
            for case, n in enumerate(DEN):
                self.controls[case, j] = local(self.sites[case, j], n, tick, same[tick], other[tick])
        delta = max(abs(self.frames[0, r, j, 76][i]-ref[3*i+j])
                    for r, ref in reference().items() for i in (0, 1) for j in range(3))
        print("587 difference", delta, flush=True)
        assert self.balance < 1e-5 and self.edge < 1e-7 and delta < 1e-5
        assert len(self.frames) == 350 and len(self.controls) == 25
        return self.frames, self.controls


def save(name, columns, rows, real):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(columns.split())
        for k, v in sorted(rows.items()):
            out.writerow((*k, *(round(x*1e10) if j in real else x for j, x in enumerate(v))))
    print(name, len(rows))


if __name__ == "__main__":
    low, high = Chain(1).collect(), Chain(2).collect()
    for first, second in zip(low, high):
        difference = max((abs(x-y)/max(1., abs(y)), k, j, x, y)
                         for k in second for j, (x, y) in enumerate(zip(first[k], second[k])))
        print("refinement", difference)
        assert difference[0] < 1e-5
    save("tests.csv", "case rho j T A J recent contrast low high energy", high[0], range(7))
    save("controls.csv", "case j t8 plus minus ansPlus ansMinus marginPlus marginMinus "
         "first last count count10", high[1], (1, 2, 5, 6))
