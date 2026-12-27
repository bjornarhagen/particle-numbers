"""Modes of the passive triangle and projection of the traveling pulse."""

import csv
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from math import factorial
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source590.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"590-echo"/"echo.py"
SPEC = spec_from_file_location("source590", SOURCE)
echo = module_from_spec(SPEC)
SPEC.loader.exec_module(echo)


def half_mask(n=8192):
    # Bound each value of 1.5 cos^16(pi*x/12) from the left.
    # Use a lower bound for pi and round each cosine term up.
    scale = 10**13
    tail = upper = 0
    d = (200000*n)**2
    terms = [factorial(2*j)*d**j for j in range(7)]
    for i in reversed(range(n)):
        v = (314159*i)**2
        c = sum(-(-scale*(-v)**j//den) for j, den in enumerate(terms))
        a = -(-3*c**16//(2*scale**15))
        # Exact integral of min(x,y)^2 over each cell, times 6.
        upper += a*a*(6*i*i+4*i+1)+2*a*tail*(6*i*i+6*i+2)
        tail += a
    result = Fraction(upper*6**4, 6*scale**2*n**4)
    print("radius six HS squared, rounded up at 1e-9",
          -(-result.numerator*10**9//result.denominator), flush=True)
    return result


def gram(a, b, dx):
    return dx*np.einsum("ijk,ljk->il", a, b)


def orthogonal(a, dx):
    e, vec = np.linalg.eigh(gram(a, a, dx))
    return np.einsum("ij,jkl->ikl", (vec/np.sqrt(e))@vec.T, a)


def link(fields, masks):
    g, h, r = masks
    u, b, c = fields[:, 0], fields[:, 1], fields[:, 2]
    return 2*np.stack((g*b+r*c, g*u+h*c, h*b+r*u), axis=1)


def modes(model, middle):
    trials = []
    for x0, i, j, m in ((0, 0, 1, 1), (-16, 1, 2, middle), (-32, 2, 0, 1)):
        if m:
            z = model.x-x0
            wave = np.where(abs(z) < 8, np.cos(np.pi*z/16), 0.)/4
            initial = np.zeros((3, model.size))
            initial[i], initial[j] = wave, m*wave
            trials.append(initial)
    basis = np.array(trials)
    symbol = 2+model.k**2
    for _ in range(200):
        off = link(basis, model.masks)
        h = np.fft.irfft(np.fft.rfft(basis)*symbol)-off
        matrix = gram(h, basis, model.dx)
        lifted = np.einsum("ij,jkl->ikl", matrix, basis)
        if np.max(abs(h-lifted)) < 1e-11:
            break
        # Precondition the Ritz residual with the free operator.
        basis = orthogonal(np.fft.irfft(np.fft.rfft(off+lifted)/symbol), model.dx)
    eigenvalues, vec = np.linalg.eigh(matrix)
    basis = np.einsum("ji,jkl->ikl", vec, basis)
    mix = gram(basis, np.array(trials[:1]), model.dx)[:, 0]
    mix /= np.linalg.norm(mix)
    residual = (np.fft.irfft(np.fft.rfft(basis)*symbol)-link(basis, model.masks)
                -eigenvalues[:, None, None]*basis)
    error = np.sqrt(np.max(np.diag(gram(residual, residual, model.dx))))
    assert np.max(abs(gram(basis, basis, model.dx)-np.eye(len(basis)))) < 1e-10
    assert error < 1e-8 and .5 <= min(eigenvalues) <= max(eigenvalues) < 2.
    print(model.size, middle, "eigenvalues", eigenvalues, "residual", error, flush=True)
    return eigenvalues, basis, mix


def phase(position, speed, frequency):
    signal = position-1j*speed/frequency
    angle = np.unwrap(np.angle(signal))
    clock = frequency*np.arange(len(angle))/8
    return np.max(abs(angle-angle[0]-clock)), np.min(abs(signal))


class Experiment(echo.Echo):
    def observe(self, y, eigenvalues, basis, mix):
        coeff = np.einsum("ijk,ajk->ai", basis, y)*self.dx
        component = (coeff[1]**2+eigenvalues*coeff[0]**2)/2
        return (*list(coeff@mix), *y[:, 0, self.size//2], sum(component))

    def energy_pair(self, z, w, amp):
        grad = np.fft.irfft(1j*self.k*np.fft.rfft(z))
        kinetic = self.dx*np.sum(grad*grad+w*w)/2
        g, h, r = self.masks

        def energy(parts):
            a, b, c = parts
            return kinetic+self.dx*np.sum(.25*(a*a+b*b+c*c)-.5*(g*a*b+h*b*c+r*c*a))

        return energy(2*z), energy(z*(2+amp*z))

    def trial(self, key, eigenvalues, basis, mix):
        m, amp = key
        field = self.prepare((0, amp, m))
        clock = np.sqrt(eigenvalues@(mix*mix))
        series = []
        for tick in range(641):
            if tick:
                self.advance(field)
                self.advance(field)
            state = field.reshape(2, 3, self.size).copy()
            state[0] -= self.background
            state /= self.scale
            row = self.observe(state, eigenvalues, basis, mix)
            series.append(row)
            if tick % 8 == 0:
                linear, full = self.energy_pair(*state, amp/100)
                if tick == 0:
                    initial, reference = full, linear
                self.balance = max(self.balance, abs(full/initial-1))
                if tick % 80 == 0:
                    self.frames[key+(tick//8,)] = (row[4], linear, *row[:4])
        q, p, center, speed, energy = np.array(series).T
        global_error, global_min = phase(q, p, clock)
        local_error, local_min = phase(center, speed, clock)
        ratio = energy/energy[0]
        count = len(eigenvalues)
        padded = list(eigenvalues)+[0.]*(3-count)
        self.controls[key] = (count, *padded, energy[0]/reference, min(ratio), max(ratio),
                              global_error, local_error, global_min, local_min)
        print(key, "clock", clock, "observations", self.controls[key][4:], flush=True)

    def collect(self):
        for m in (-1, 0, 1):
            self.prepare((0, 0, m))
            spectral = modes(self, m)
            for amp in (0, 6, 12):
                self.trial((m, amp), *spectral)
        print("relative energy drift", self.balance)
        assert self.balance < 1e-5
        assert len(self.frames) == 81 and len(self.controls) == 9
        return self.frames, self.controls


def save(name, header, rows, exact=()):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(("m amp "+header).split())
        for key, values in sorted(rows.items()):
            out.writerow((*key, *(v if j in exact else round(1e10*v)
                                  for j, v in enumerate(values))))
    print(name, len(rows))


if __name__ == "__main__":
    bound = half_mask()
    print("below one", bound < 1)
    low, high = Experiment(1).collect(), Experiment(2).collect()
    for a, b in zip(low, high):
        change = max((abs(x-y)/max(1., abs(y)), k, i, x, y)
                     for k in b for i, (x, y) in enumerate(zip(a[k], b[k])))
        print("refinement", change)
        assert change[0] < 1e-5
    save("tests.csv", "t L Q q p center velocity", high[0])
    save("controls.csv", "modes low middle high fraction minRatio maxRatio phase local "
         "minAmp minLocal", high[1], (0,))
