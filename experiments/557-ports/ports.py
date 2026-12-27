"""Four simultaneous output powers of two coherent classical filters."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
MODEL = ROOT/"source553.py"
if not MODEL.exists():
    MODEL = ROOT.parent/"553-coherent"/"coherent.py"
SPEC = spec_from_file_location("source553", MODEL)
wave = module_from_spec(SPEC)
SPEC.loader.exec_module(wave)
ARM = (np.array([[1, 1], [1, -1]])/sqrt(2), np.array([[1, -1j], [1, 1j]])/sqrt(2))
SPACE = [np.array([[cos(a), sin(a)], [-sin(a), cos(a)]]) for a in (pi/8, 3*pi/8)]
HEADER = "mode R l a0 a1 b0 b1 e00 e01 e10 e11 score".split()


def signals(radius, level):
    # Reproduce both evolved envelopes of 553, including the detector fields.
    n, rate = radius*64*level, 64*level
    k = np.fft.fftfreq(n, radius/n)
    y = wave.launch(0, radius, n)
    reference = wave.conserved(y, k, 2)
    w = 1/(2-2**(1/3))
    steps = [(h/rate, wave.pulse.wave_step(k, h/rate)) for h in (w, 1-2*w, w)]
    for tick in range(225):
        if tick:
            for _ in range(rate//16):
                for h, factors in steps:
                    wave.pulse.kick(y, h/2, 2)
                    wave.pulse.drift(y, factors)
                    wave.pulse.kick(y, h/2, 2)
        assert np.max(np.abs(wave.conserved(y, k, 2)-reference)) < 1e-5
        yield y[0]


def pack(u):
    # Arm, then half-ring sign, then opposite-site pair.
    n = u.shape[1]
    first = np.arange(n//4, 3*n//4)
    pairs = u[:, [first, (first+n//2) % n]]
    # The first pair is on the boundaries. Split its power between
    # the two assignments with a factor 1/sqrt(2) on the fields.
    split = pairs[:, :, :1]/sqrt(2)
    return np.concatenate([pairs[:, :, 1:], split, split[:, ::-1]], axis=2)


def through(a, b, field):
    def arm(f):
        return np.einsum("ik,kjn->ijn", a, f)

    def space(f):
        return np.einsum("jk,ikn->ijn", b, f)

    ports = space(arm(field))
    assert np.max(np.abs(ports-arm(space(field)))) < 1e-8
    return np.sum(np.abs(ports)**2, axis=-1)


def analyze(parts, total):
    settings = np.empty((2, 2, 2, 2))
    for x, a in enumerate(ARM):
        for y, b in enumerate(SPACE):
            powers = sum(through(a, b, f) for f in parts)
            assert abs(powers.sum()/total-1) < 1e-8
            settings[x, y] = powers/total/4
    return settings


def summary(weights):
    assert np.min(weights) >= -1e-12
    assert np.max(np.abs(weights.sum(axis=(2, 3))-.25)) < 1e-8
    p = 4*weights[:, :, 0, :].sum(axis=-1)
    q = 4*weights[:, :, :, 0].sum(axis=-1)
    assert np.max(np.abs(p[:, 0]-p[:, 1])) < 1e-8
    assert np.max(np.abs(q[0]-q[1])) < 1e-8
    e = 8*(weights[:, :, 0, 0]+weights[:, :, 1, 1])-1
    return np.array([*(2*p[:, 0]-1), *(2*q[0]-1), *e.flat, e.sum()-2*e[1, 1]])


def binary(arm_fraction, site_fraction, shared):
    # Only the marginal fractions are available. A local sign is positive
    # when its uniform number is less than its own setting's fraction.
    out = np.empty((2, 2, 2, 2))
    for x, p in enumerate(arm_fraction):
        for y, q in enumerate(site_fraction):
            both = min(p, q) if shared else p*q
            out[x, y] = np.array([[both, p-both], [q-both, 1-p-q+both]])/4
    return summary(out)


def experiment(radius, level, old):
    table = []
    for tick, u in enumerate(signals(radius, level)):
        total = np.sum(np.abs(u)**2)
        full = pack(u)
        shifted = full[:, ::-1]
        even, odd = (full+shifted)/2, (full-shifted)/2
        original = summary(analyze([full], total))
        prior = old[radius, tick]
        assert abs(total/u.shape[1]-prior[0]) < 1e-5
        assert abs(original[0]-prior[1]) < 1e-5
        p, q = (1+original[:2])/2, (1+original[2:4])/2
        data = np.array([original, summary(analyze([shifted], total)),
                         summary(analyze([even, odd], total)),
                         binary(p, q, False), binary(p, q, True)])
        assert np.max(np.abs(data[:, :4]-original[:4])) < 1e-8
        assert np.max(np.abs(data[2:, -1])) <= 2+1e-8
        table.append(data)
    return np.swapaxes(np.array(table), 0, 1)


def run():
    ref = ROOT/"553-tests.csv"
    if not ref.exists():
        ref = ROOT.parent/"553-coherent"/"tests.csv"
    with ref.open(newline="") as handle:
        old = {(int(r["R"]), int(r["l"])): (int(r["total"])*1e-7, int(r["re"])*1e-7)
               for r in csv.DictReader(handle)}
    assert len(old) == 450
    values = {}
    for radius in (12, 24):
        coarse = experiment(radius, 1, old)
        fine = experiment(radius, 2, old)
        change = np.max(np.abs(fine-coarse))
        print("radius", radius, "change", change, "scores at 122", fine[:, 122, -1].tolist())
        print("above 2", np.sum(fine[0, :, -1] > 2), "peak", np.max(fine[0, :, -1]),
              "closest to 2", np.min(np.abs(fine[0, :, -1]-2)),
              "threshold flips", np.sum((fine[0, :, -1] > 2) != (coarse[0, :, -1] > 2)))
        assert change < .0002
        values[radius] = fine
    return values


if __name__ == "__main__":
    data = run()
    for name, modes in (("tests.csv", [0]), ("controls.csv", [1, 2, 3, 4])):
        with (ROOT/name).open("w", newline="") as handle:
            out = csv.writer(handle, lineterminator="\n")
            out.writerow(HEADER)
            for mode in modes:
                for radius in (12, 24):
                    for l, row in enumerate(data[radius][mode]):
                        out.writerow([mode, radius, l, *np.rint(row*1e7).astype(int)])
        print(name, 450*len(modes))
