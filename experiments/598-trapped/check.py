"""Finite-difference block inverse iteration and independent phase changes."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from math import factorial
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay590.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"590-echo"/"check.py"
SPEC = spec_from_file_location("replay590", SOURCE)
echo = module_from_spec(SPEC)
SPEC.loader.exec_module(echo)


def radius_six(details):
    # Upper rectangles, replacing min(x,y) by its highest value
    # on each cell. Degree-16 cosine bound with pi >= 3.14159.
    n = 16384
    q = 10**12
    d = (200000*n)**2
    factors = [d**(8-j)*factorial(16)//factorial(2*j) for j in range(9)]
    scale = factors[0]
    upper = tail = 0
    for i in reversed(range(n)):
        arg = -(314159*i)**2
        c = 0
        for f in reversed(factors):
            c = c*arg+f
        bound = (q*c+scale-1)//scale
        value = 3*bound**16//(2*q**15)+1
        upper += (i+1)**2*value*(value+2*tail)
        tail += value
    if details:
        print("HS squared upper rectangles", upper*6**4/(q*q*n**4), flush=True)
    assert upper*6**4 < q*q*n**4


def channels(u, masks):
    g, h, r = masks
    return 2*np.array([g*u[1]+r*u[2], g*u[0]+h*u[2], r*u[0]+h*u[1]])


def normalized(block):
    # Modified Gram-Schmidt on the last axis.
    for i in range(block.shape[-1]):
        u = block[:, :, i]
        for j in range(i):
            v = block[:, :, j]
            u -= v*np.sum(v*u)
        u /= np.sqrt(np.sum(u*u))
    return block


def eigenvectors(sim, m, details):
    size = len(sim.x)
    # Frequency symbol of the order-twelve Laplacian.
    theta = 2*np.pi*np.fft.rfftfreq(size)
    symbol = np.full(len(theta), 2.)
    for j, w in enumerate(sim.weights, 1):
        symbol += 2*w*(1-np.cos(j*theta))
    symbol = symbol[None, :, None]
    masks = [mask[:, None] for mask in sim.masks]
    starts = []
    for i, j, mask in ((0, 1, 0), (0, 2, 2), (1, 2, 1)):
        if mask == 1 and m == 0:
            continue
        seed = np.zeros((3, size))
        seed[i], seed[j] = abs(sim.masks[mask]), sim.masks[mask]
        starts.append(seed)
    block = normalized(np.stack(starts, axis=-1))
    for iteration in range(140):
        # Invert H on the previous subspace by a contraction
        # with norm at most 3/4 before orthonormalization.
        v = block
        for j in range(100):
            rhs = block+channels(v, masks)
            trial = np.fft.irfft(np.fft.rfft(rhs, axis=1)/symbol, axis=1)
            if np.max(abs(trial-v)) < 1e-14:
                break
            v = trial
        block = normalized(trial)
        h = 2*block-channels(block, masks)
        for i in range(len(starts)):
            h[:, :, i] -= sim.laplace(block[:, :, i])
        gram = np.einsum("ijk,ijl->kl", block, h)
        residual = h-np.einsum("ijk,kl->ijl", block, gram)
        if np.max(abs(residual)) < 5e-12:
            break
    squared, rotation = np.linalg.eigh(gram)
    vectors = np.einsum("ijk,kl->ijl", block, rotation)
    gap = np.einsum("ijk,kl->ijl", h, rotation)-vectors*squared
    error = np.max(np.sqrt(np.sum(gap**2, axis=(0, 1))))
    assert error < 1e-8 and min(squared) >= .5 and max(squared) < 2
    # Stored columns have Euclidean norm 1. Divide projections
    # by sqrt(cells) to recover spatial normalization.
    trial = np.maximum(0., np.cos(np.pi*sim.x/16))*(abs(sim.x) < 8)
    mix = trial@(vectors[0]+vectors[1])
    mix /= np.linalg.norm(mix)
    clock = np.sqrt(np.dot(squared, mix**2))
    if details:
        print(sim.cells, "m", m, "lambda", squared, "residual", error,
              "steps", iteration+1, "clock", clock, flush=True)
    return squared, vectors, mix, clock


def tracking(position, velocity, clock):
    phasor = clock*position-1j*velocity
    changes = np.angle(phasor[1:]*np.conj(phasor[:-1]))-clock/8
    return np.max(abs(np.cumsum(changes))), np.min(abs(phasor))/clock


class Replay(echo.Replay):
    def record(self, key, spectrum):
        m, amp = key
        squared, vectors, mix, clock = spectrum
        y, p = self.prepare((0, amp, m))
        g, h, r = self.masks
        rows = np.empty((641, 5))
        center = 96*self.cells
        for tick in range(641):
            if tick:
                self.advance(y, p, None, 1)
            proj = np.einsum("ijk,lij->lk", vectors, np.stack([y, p]))/np.sqrt(self.cells)
            energy = np.sum(proj[0]**2*squared+proj[1]**2)/2
            rows[tick] = energy, proj[0]@mix, proj[1]@mix, y[0, center], p[0, center]
            if tick % 8:
                continue
            kinetic = .5*np.sum(p*p-y*self.laplace(y))
            a, b, c = y*(2+self.amplitude*y)
            physical = kinetic+np.sum(.25*(a*a+b*b+c*c)-.5*(a*g*b+b*h*c+c*r*a))
            u, v, w = y
            linear = (kinetic+np.sum(u*u+v*v+w*w-2*(u*g*v+v*h*w+w*r*u)))/self.cells
            if tick == 0:
                initial, total = physical, linear
            self.drift = max(self.drift, abs(physical-initial)/initial)
            if tick % 80 == 0:
                self.data[key+(tick//8,)] = (energy, linear, *rows[tick, 1:])
        phase, minimum = tracking(rows[:, 1], rows[:, 2], clock)
        local, center_min = tracking(rows[:, 3], rows[:, 4], clock)
        ratio = rows[:, 0]/rows[0, 0]
        padded = np.pad(squared, (0, 3-len(squared)))
        self.summary[key] = (len(squared), *padded, rows[0, 0]/total, ratio.min(), ratio.max(),
                             phase, local, minimum, center_min)

    def simulate(self, details):
        for middle in (0, 1, -1):
            self.prepare((0, 0, middle))
            spectrum = eigenvectors(self, middle, details)
            for amp in (0, 6, 12):
                self.record((middle, amp), spectrum)
        if details:
            print("drift", self.drift, flush=True)
        assert len(self.data) == 81 and len(self.summary) == 9 and self.drift < 1e-5
        return self.data, self.summary


def compare(name, labels, count, low, high, details):
    change = cross = (0.,)
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == labels.split()
        for k, row in zip(sorted(high), reader, strict=True):
            assert tuple(map(int, row[:count])) == k
            for j, (a, b, item) in enumerate(zip(low[k], high[k], row[count:], strict=True)):
                if count == 2 and j == 0:
                    assert a == b == int(item)
                else:
                    change = max(change, (abs(a-b)/max(1., abs(b)), k, j))
                    cross = max(cross, (abs(b-int(item)*1e-10)/max(1., abs(b)), k, j))
    if details:
        print(name, "refinement", change, "cross", cross)
    assert max(change[0], cross[0]) < 1e-5


def verify(details):
    radius_six(details)
    low, first = Replay(16, 192).simulate(details)
    high, second = Replay(24, 256).simulate(details)
    compare("tests.csv", "m amp t L Q q p center velocity",
            3, low, high, details)
    compare("controls.csv", "m amp modes low middle high fraction minRatio maxRatio "
            "phase local minAmp minLocal", 2, first, second, details)
    print("598 verified nine launches and 81 projections")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
