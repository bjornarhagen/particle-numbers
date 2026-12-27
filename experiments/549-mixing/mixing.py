"""Fourier collocation of the damped wave, including its cubic force."""

import csv
from cmath import exp
from math import floor, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def lists(length, pair):
    impulse = [1]+[0]*(length-1)
    ones = [1]*length
    if pair == 0:
        return impulse, impulse
    if pair == 1:
        return ones, ones
    if pair == 2:
        return [(-1)**j for j in range(length)], ones
    return ([j % 3 - 1 for j in range(length)],
            [(j*j+2*j+2) % 3 - 1 for j in range(length)])


def convolution(a, b):
    c = [0]*(len(a)+len(b)-1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            c[j+k] += x*y
    return c


class Grid:
    def __init__(self, length):
        self.n = n = 64*length
        self.linear = [1-(min(k, n-k)/2.5)**2 for k in range(n)]
        self.rev = [int(format(j, '0'+str(n.bit_length()-1)+'b')[::-1], 2)
                    for j in range(n)]
        self.positive = [exp(1j*tau*j/n) for j in range(n//2)]
        self.negative = [z.conjugate() for z in self.positive]

    def fft(self, samples, forward):
        n = self.n
        roots = self.negative if forward else self.positive
        arr = [samples[j] for j in self.rev]
        m = 1
        while m < n:
            scale = n//(2*m)
            for off in range(m):
                phase = roots[off*scale]
                for j in range(off, n, 2*m):
                    x, y = arr[j], arr[j+m]*phase
                    arr[j], arr[j+m] = x+y, x-y
            m *= 2
        if forward:
            return [x/n for x in arr]
        return arr

    def force(self, u, v, cubic):
        if cubic:
            samples = self.fft(u, False)
            product = self.fft([z*(z.real*z.real+z.imag*z.imag) for z in samples], True)
        else:
            product = [0j]*self.n
        return [a*x-.5*y-p for a, x, y, p in zip(self.linear, u, v, product)]

    def integrate(self, u, v, cubic, t, steps):
        dt = t/steps

        def shift(x, slope, scale):
            return [a+scale*b for a, b in zip(x, slope)]

        def update(x, k1, k2, k3, k4):
            return [a+dt/6*(b+2*(c+d)+e)
                    for a, b, c, d, e in zip(x, k1, k2, k3, k4)]

        for _ in range(steps):
            f1 = self.force(u, v, cubic)
            v2 = shift(v, f1, dt/2)
            f2 = self.force(shift(u, v, dt/2), v2, cubic)
            v3 = shift(v, f2, dt/2)
            f3 = self.force(shift(u, v2, dt/2), v3, cubic)
            v4 = shift(v, f3, dt)
            f4 = self.force(shift(u, v3, dt), v4, cubic)
            u = update(u, v, v2, v3, v4)
            v = update(v, f1, f2, f3, f4)
        return u


def read(grid, spectrum, sites, shift, noise, quantized):
    # A DFT of every n/sites-th sample adds modes congruent modulo sites.
    n = grid.n
    if quantized:
        def quantize(x):
            return floor(x*2**24+.5)/2**24

        assert shift == noise == 0
        u = grid.fft(spectrum, False)
        # Quantize the whole fine grid before taking the requested subset.
        spectrum = grid.fft([complex(quantize(z.real), quantize(z.imag)) for z in u], True)
    first, length = 10*(n//64), n//64
    out = []
    for i in range(first, first+2*length-1):
        value = 0j
        for k in range(i, n, sites):
            frequency = k if k < n//2 else k-n
            value += spectrum[k]*exp(1j*shift*frequency)
        out.append(value.real + (noise if i == first else 0))
    return out


def trial(grid, length, pair, sign, code):
    a, b = lists(length, pair)
    h = 1/(128*length**2)
    gain = (h/length)**2
    sites = (16 if code == 3 else 32)*length
    u = [0j]*grid.n
    u[0] = int(code != 1)
    for j, (x, y) in enumerate(zip(a, b)):
        u[2*length+j] = x/length
        u[8*length+j] = y/length
    v = [-1.25*x for x in u]
    u[10*length] += sign*gain/32
    shift = sign*gain/(1024*length)
    noise = gain*(.75 if code == 4 else sign/8)
    t = h*(1+sign/(128*length))
    scores = []
    for steps in (2, 4):
        result = grid.integrate(u, v, code != 2, t, steps)
        coefficients = read(grid, result, sites, shift, noise, code == 5)
        scores.append([-x/gain for x in coefficients])
    coarse, fine = scores
    change = max(abs(a-b) for a, b in zip(coarse, fine))
    decoded = [floor(z+.5) for z in fine]
    if code == 5:
        assert decoded == [floor(z+.5) for z in coarse]
    truth = convolution(a, b)
    miss = sum(x != y for x, y in zip(decoded, truth))
    error = max(abs(x-y) for x, y in zip(fine, truth))
    return sites, decoded, miss, error, change


def run():
    tests, controls = [], []
    worst_change = worst_error = 0.
    for length in (2, 4, 8, 16, 32):
        grid = Grid(length)
        p = 17+6*(length.bit_length()-1)
        fft = 3*length*length.bit_length()+2*length
        for pair in range(4):
            for sign in (0, -1, 1):
                sites, d, misses, err, delta = trial(grid, length, pair, sign, 0)
                worst_change, worst_error = max(delta, worst_change), max(err, worst_error)
                tests.append((length, pair, sign, sites, p, length**2, fft, d[0],
                              d[length-1], d[-1], misses, floor(err*10000+.5)))
        for code in range(1, 6):
            sites, d, misses, err, delta = trial(grid, length, 0, 0, code)
            if code != 5:
                worst_change = max(delta, worst_change)
            controls.append((length, code, sites, d[0], misses))
        print(length, "24-bit control", controls[-1])
    print("largest change", worst_change, "largest trial error", worst_error)
    assert worst_change < 5e-6
    return tests, controls


if __name__ == "__main__":
    tests, controls = run()
    header = "L pair sign sites frac direct fft first middle last miss error"
    for name, head, rows in (("tests.csv", header, tests),
                             ("controls.csv", "L code sites first miss", controls)):
        with (ROOT/name).open("w", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(head.split())
            out.writerows(rows)
        print(name, len(rows))
