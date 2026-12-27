"""Separate initial Fourier bands in the two grid trajectories. Run python run.py 187."""
from bisect import bisect_right
import csv
from math import ceil, exp, pi
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
L, END = 8*pi, 24
KEEP = np.arange(-2, 3)
CUTS = (1, 2, 4, 6, 8, 10, 13, 18)
BANDS = ("low", "3-18", "19-36", "37-69", "near72", "72", "75-141", "near144", "144", "147+")
SWAPS = ("0-2", "0-36", "0-72", "72", "144", "near72", "near144", "70-74", "142-146",
         "65-69", "137-141", "centers", "neighbors", "both", "3-36", "37-72")


def save(name, header, table):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(table)


def marks():
    path = HERE/"masks.csv"
    if not path.exists():
        path = HERE.parent/"160-binary"/"masks.csv"
    with path.open(newline="") as stream:
        row, = [a for a in csv.DictReader(stream) if (a["case"], a["N"]) == ("156", "72")]
    return np.array(list(map(int, row["forward"])))


def select(name, index):
    if name in ("72", "144"):
        return index == int(name)
    if name == "147+":
        return index >= 147
    if name == "low":
        return index <= 2
    if "-" in name:
        start, end = map(int, name.split("-"))
        return (start <= index) & (index <= end)
    if name.startswith("near"):
        x = int(name[4:])
        return (index != x) & (abs(index-x) <= 2)
    combos = {"centers": ("72", "144"), "neighbors": ("near72", "near144"),
              "both": ("70-74", "142-146")}
    x, y = combos[name]
    return select(x, index) | select(y, index)


def velocity(bits, q, method, count):
    width = q//count
    z = (np.arange(width)+.5)/width
    x = 1-abs(2*z-1)
    active = np.repeat(bits, count)
    if method == "C":
        pulse = x**3*(10-15*x+6*x*x)
        return 27*np.kron(active, pulse)-3
    part = x**4*(2.5-3*x+x*x)/2
    integral = np.where(z <= .5, part, .5-part)
    # P in units of lattice spacing, at each midpoint.
    base = (9*(np.cumsum(active)-active)-2*np.arange(len(active)))*1.5
    primitive = width*(base[:, None]+27*np.outer(active, integral)-3*z).ravel()
    return np.roll(primitive, -1)-primitive


def radius(u):
    edge = np.roll(u, -1)-u
    length = abs(edge)
    direct = np.zeros_like(u)
    np.divide(edge.real, length, out=direct.real, where=length > 0)
    np.divide(edge.imag, length, out=direct.imag, where=length > 0)
    return min(abs(u+direct*(-(u.conjugate()*direct).real).clip(0, length)))


def read(u):
    angle = np.angle(np.roll(u, -1)*u.conj()).sum()/(2*pi)
    return round(angle), radius(u)


def average(z, tick):
    return .5*(z+np.roll(z, 1 if tick % 2 else -1, axis=-1))


class Grid:
    def __init__(self, bits, q, method):
        self.q, self.method = q, method
        n = 72*q
        h = L/n
        self.v = np.array([velocity(bits, q, method, m) for m in (1, 2)])
        self.index = np.minimum(np.arange(n), n-np.arange(n))
        self.n, self.h, self.stagger = n, h, method == "D"
        if self.stagger:
            self.last = 2*ceil(END/h)
            self.fraction = END/h-self.last/2+1
            self.d = h/2
            rho = exp(-self.d/4)
            self.scale, self.b = self.d*rho, rho**2
            self.c, self.omega = 1+rho*rho, self.d**2*rho
            self.mult = np.cos(pi*KEEP/n)
            self.linear = self.c*self.mult
        else:
            self.last = ceil(2*END/h)
            self.fraction = 1.
            self.d = END/self.last
            g = self.d/4
            self.scale, self.b = self.d*(1-g), (1-g)/(1+g)
            self.c, self.omega = 2/(1+g), self.d**2/(1+g)
            self.mult = np.ones(5)
            self.linear = self.c-4*self.omega*np.sin(pi*KEEP/n)**2/h**2
        self.phase = [np.exp(-2j*pi*KEEP*offset/n)/n
                      for offset in (.5, 1 if self.stagger else .5)]
        self.key = q, method

    def basis(self, z, tick):
        return np.fft.fft(z, axis=-1)[..., KEEP]*self.phase[tick % 2]

    def input(self, cur, tick):
        return average(cur, tick) if self.stagger else cur

    def step(self, old, u, force):
        if self.stagger:
            return self.c*u-self.b*old+self.omega*force
        lap = np.roll(u, -1, axis=-1)+np.roll(u, 1, axis=-1)-2*u
        return self.c*u-self.b*old+(self.omega/self.h**2)*lap+self.omega*force

    def finish(self, old, new):
        return old+self.fraction*(new-old)

    def initial(self):
        # Project only at launch. The ten evolved differences need not stay in their bands.
        mask = np.array([select(name, self.index) for name in BANDS])
        assert (mask.sum(axis=0) == 1).all()
        vhat = np.fft.fft(self.v, axis=-1)/self.n
        dhat = vhat[0]-vhat[1]
        rows = []
        for band, keep in zip(BANDS, mask, strict=True):
            norms = np.linalg.norm(np.vstack((vhat, dhat))[:, keep], axis=1)
            rows.append((*self.key, band, keep.sum(), *norms))
        old = np.zeros((2+len(BANDS), self.n), complex)
        old[:2] = 1
        cur = old.copy()
        cur[:2] += 1j*self.scale*self.v
        cur[2:] = 1j*self.scale*np.fft.ifft(self.n*dhat*mask, axis=-1).real
        return rows, old, cur

    def separate(self):
        launches, old, cur = self.initial()
        dims = (1+2*(1+len(CUTS)), len(BANDS), len(KEEP))
        prior = np.zeros(dims, complex)
        low = prior.copy()
        low[0, 0] = self.basis(cur[0]-cur[1], 1)
        worst = 0.
        for tick in range(1, self.last):
            worst = max(worst, mismatch(cur))
            m = self.input(cur, tick)
            square = abs(m[:2])**2
            a, b = 1-square[0]-square[1], -m[0]*m[1]
            force = np.empty_like(cur)
            force[:2] = (1-square)*m[:2]
            force[2:] = a*m[2:]+b*m[2:].conj()
            nxt = self.step(old, m, force)

            ma, mb = a.mean(), b.mean()
            future = ((self.linear+self.omega*ma*self.mult)*low-self.b*prior+
                      self.omega*mb*self.mult*low[..., ::-1].conj())
            sources = np.stack(((a-ma)*m[2:], (b-mb)*m[2:].conj()))
            i = 1+2*bisect_right(CUTS, tick*self.d)
            future[i:i+2] += self.omega*self.basis(sources, tick+1)
            if tick == self.last-1:
                worst = max(worst, mismatch(nxt))
                final, parts = self.finish(old, nxt), self.finish(prior, future)
            old, cur = cur, nxt
            prior, low = low, future
        worst = max(worst, mismatch(final))
        delta = final[0]-final[1]
        projected = self.basis(delta, 0)
        residual = np.linalg.norm(parts.sum(axis=(0, 1))-projected)
        size = np.linalg.norm(projected)
        assert size > 0
        rows = []
        fractions = np.zeros(dims[:2])
        for i in range(dims[0]):
            for j in range(dims[1] if i else 1):
                channel = "init" if not i else "A" if i % 2 else "B"
                vector = parts[i, j]
                w = np.vdot(projected, vector).real/size**2
                fractions[i, j] = w
                rows.append((*self.key, BANDS[j], channel, (i-1)//2, np.linalg.norm(vector), w))
        totals = fractions.sum(axis=0)
        weight = abs(fractions[1:]).sum()
        early = abs(fractions[1:7]).sum()/weight if weight else 0.
        share = size**2/np.mean(abs(delta)**2)
        record = (*self.key, *read(final[0]), *read(final[1]), worst, residual, size, share,
                  totals.sum(), totals[1:].sum(), weight, early, *totals[[5, 8, 4, 7]])
        return launches, record, rows

    def intervene(self):
        rows = []
        diff = np.fft.fft(self.v[0]-self.v[1])
        for i in range(0, len(SWAPS), 2):
            names = SWAPS[i:i+2]
            corrections = np.array([np.fft.ifft(diff*select(s, self.index)).real for s in names])
            launch = (self.v[None, :, :]+corrections[:, None, :]*np.array([[-1], [1]]))
            old = np.ones_like(launch, complex)
            cur = old+1j*self.scale*launch
            for tick in range(1, self.last):
                u = self.input(cur, tick)
                nxt = self.step(old, u, (1-abs(u)**2)*u)
                if tick == self.last-1:
                    final = self.finish(old, nxt)
                old, cur = cur, nxt
            for j, name in enumerate(names):
                rms = np.sqrt(np.mean(corrections[j]**2))
                rows.append((*self.key, name, select(name, self.index).sum(), rms,
                             *np.mean(self.v**2, axis=1), *np.mean(launch[j]**2, axis=1),
                             *read(final[j, 0]), *read(final[j, 1])))
        return rows


def mismatch(u):
    assert np.isfinite(u).all()
    return abs((u[0]-u[1])-u[2:].sum(axis=0)).max()


def run():
    launch, balances, terms, swaps = [], [], [], []
    for q in (64, 128):
        for method in "CD":
            print("187", q, method, "separation", flush=True)
            grid = Grid(marks(), q, method)
            starts, scores, frac = grid.separate()
            launch.extend(starts)
            balances.append(scores)
            terms.extend(frac)
            print("187", q, method, "interventions", flush=True)
            swaps.extend(grid.intervene())

    save("launch", "q method band modes rms_x rms_y rms_difference", launch)
    save("balances", "q method winding_x radius_x winding_y radius_y max_error low_error "
         "projected_norm projected_share total high absolute early center72 center144 near72 near144",
         balances)
    save("contributions", "q method band channel interval norm fraction", terms)
    save("interventions", "q method swap modes rms_change initial_x initial_y after_x after_y "
         "winding_x radius_x winding_y radius_y", swaps)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
