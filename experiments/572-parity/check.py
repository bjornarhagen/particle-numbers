"""Finite differences, with independently constructed signed readers."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay570.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"570-corridor"/"check.py"
SPEC = spec_from_file_location("replay570", SOURCE)
line = module_from_spec(SPEC)
SPEC.loader.exec_module(line)
fd = line.fd
Y = line.Y
BASE = (28, -4, 65, 72)


def free(x, t, mode, sign, shift):
    if mode == 0:
        return sign*1j*np.ones_like(x), np.zeros_like(x)
    f, slope = fd.shape(x+54-t-shift*.125)
    angle = .6*sign*f
    c = np.cos(angle)+1j*np.sin(angle)
    return c, -1j*.6*sign*c*slope


def trial(method, key):
    mode, n, a, amp, ref, s, r, sign, shift = key
    y, p = method.prepare((0, n, a, amp, ref, s, r))
    y[2], p[2] = free(method.x, 0, mode, sign, shift)
    base = 1 if mode else 1j*sign
    start = method.energy(y, p, base)
    residual = 0.
    for t in range(33):
        if t:
            method.run(y, p, None, 1)
        method.drift = max(method.drift, abs(method.energy(y, p, base)/start-1))
        edge = method.edge
        c, vel = free(method.x[edge], t, mode, sign, shift)
        ez = y[:, edge].copy()
        ep = p[:, edge].copy()
        ez[0] -= 1
        ez[2] -= c
        ep[2] -= vel
        residual = max(residual, np.max(abs(ez)), np.max(abs(ep)))
    sample = np.stack((y[:, ::method.sample], p[:, ::method.sample]))
    sample[:, 1] *= method.b
    return sample, residual


def reader(records, mode, extended):
    c, vel = free(line.X[Y], 32, mode, 1, 0)
    rows = [c.imag]
    if mode and extended:
        rows += [c.real, -vel.imag]
    matrix = np.array(rows)
    gram = matrix@matrix.T

    def remove(v):
        return v-matrix.T@np.linalg.solve(gram, matrix@v)

    result = np.zeros_like(c.real)
    for r in (-1, 1):
        plane = records[(mode, *BASE, 1, r, 1, 0)][0][0, 2, Y].imag
        z = remove(plane)
        result += r*z/line.length(z)
    w = remove(result)
    return w/(8*line.length(w))


def simulate(cells, rate, details):
    m = line.Replay(cells, rate)
    records, tests, controls = {}, {}, {}
    for mode in (0, 1):
        # In the moving case an O(1) phase pulse is rejected by the
        # filter before resolving its O(b^2) perturbation. Use a
        # shorter step for this cancellation-sensitive comparison.
        m.rate = rate*(2 if mode else 1)
        keys = []
        for r, sign in product((1, -1), repeat=2):
            keys.append((mode, *BASE, -1, r, sign, 0))
            for n, a, amp in product((28, 56), (-4, 4), (65, 72)):
                keys.append((mode, n, a, amp, 137-amp, 1, r, sign, 0))
            if mode:
                for n, shift in product((28, 56), (-1, 1)):
                    keys.append((mode, n, -4, 65, 72, 1, r, sign, shift))
        direct = 0
        for key in keys:
            _, n, a, amp, ref, s, r, sign, shift = key
            canonical = s == sign == 1
            mirror_test = key[1:5] == BASE and shift == 0 and s != sign
            shifted_test = n == 56 and r == 1 and sign == -1 and shift != 0
            if canonical or mirror_test or shifted_test:
                records[key] = trial(m, key)
                direct += 1
        # The Fourier driver evolves all 88 launches. Here we also
        # test the two symmetries directly on ten extra launches,
        # then obtain the remaining states by exact conjugation.
        assert direct == (30 if mode else 20)
        for key in keys:
            if key in records:
                continue
            s, r, sign, shift = key[-4:]
            reference, edge = records[key[:5]+(1, s*r, 1, shift)]
            copy = reference.copy()
            if s == -1:
                copy[:, 0] = copy[:, 0].conj()
            if sign == -1:
                copy[:, 2] = copy[:, 2].conj()
            records[key] = copy, edge
        if details:
            print(cells, mode, "rate", m.rate, "drift", m.drift, "direct", direct,
                  "completed", len(records), flush=True)
    filters = {k: [reader(records, k, e) for e in (0, 1)] for k in (0, 1)}
    for k, (state, edge) in records.items():
        mode, n, a, amp, ref, s, r, sign, shift = k
        other = records[k[:7]+(-sign, shift)][0].copy()
        blind = np.max(abs(fd.size2(other[0, 2])-fd.size2(state[0, 2])))
        carrier = np.max(abs(state[:, 1]-other[:, 1]))
        other[:, 2] = other[:, 2].conj()
        m.symmetry = max(m.symmetry, np.max(abs(state-other)))
        if s < 0:
            alt = records[k[:5]+(1, -r, sign, shift)][0].copy()
            alt[:, 0] = alt[:, 0].conj()
            m.symmetry = max(m.symmetry, np.max(abs(alt-state)))
        observed = state[0, 2, Y]
        base = free(line.X[Y], 32, mode, sign, shift)[0]
        scores = [np.dot(f, observed)*n**2 for f in filters[mode]]
        raw = [np.dot(f, base.imag)*n**2 for f in filters[mode]]
        perturbed = [z.imag*np.cos(np.pi/180)+d*z.real*np.sin(np.pi/180)
                     for z in scores for d in (-1, 1)]
        tests[k] = (scores[0].imag, scores[1].imag, *perturbed)
        controls[k] = (blind, carrier, *raw, n*n*line.length(observed-base), edge)
    worst = max(v[-1] for v in controls.values())
    if details:
        print("edge", worst, "symmetry", m.symmetry, "blind", max(v[0] for v in controls.values()),
              "carrier", max(v[1] for v in controls.values()), flush=True)
    assert m.drift < 1e-5 and m.symmetry < 1e-7 and worst < 1e-6
    assert len(controls) == len(tests) == 88
    return tests, controls


def compare(name, columns, low, high, details):
    expected = "mode den a signal reference sigma rho tau shift "+columns
    refinement = cross = 0.
    worst_change = worst_saved = None
    with (HERE/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == expected.split()
        for k, row in zip(sorted(high), reader, strict=True):
            assert tuple(map(int, row[:9])) == k
            for field, a, b, value in zip(columns.split(), low[k], high[k], row[9:], strict=True):
                c = int(value)*1e-8
                if name == "tests.csv":
                    assert (a >= 0) == (b >= 0) == (c >= 0), (k, a, b, c)
                if abs(a-b)/max(1, abs(b)) > refinement:
                    refinement = abs(a-b)/max(1, abs(b))
                    worst_change = k, field, a, b, c
                if abs(b-c)/max(1, abs(b)) > cross:
                    cross = abs(b-c)/max(1, abs(b))
                    worst_saved = k, field, a, b, c
    if details:
        print(name, "max refinement", refinement, worst_change, "cross", cross, worst_saved)
    assert max(cross, refinement) < 1e-5


def verify(details):
    low, first = simulate(16, 192, details)
    high, second = simulate(24, 256, details)
    compare("tests.csv", "simple extra minus1 plus1 minus2 plus2", low, high, details)
    compare("controls.csv", "blind carrier free1 free2 change edge", first, second, details)
    if details:
        for mode, shifted in ((0, False), (1, False), (1, True)):
            group = [(k[5]*k[6]*k[7], v) for k, v in high.items() if k[0] == mode
                     and bool(k[8]) == shifted and (shifted or k[1:5] != BASE)]
            print(mode, shifted, "correct", [sum((v[i] >= 0) == (p > 0) for p, v in group)
                                             for i in range(6)], "of", len(group))
        print("least absolute signed readout", min(abs(x) for v in high.values() for x in v))
    print("572 verified 88 signed trials and 88 conjugation controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
