"""A signed receiver readout of the three live wave fields."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source570.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"570-corridor"/"corridor.py"
SPEC = spec_from_file_location("source570", SOURCE)
line = module_from_spec(SPEC)
SPEC.loader.exec_module(line)
Y = line.Y
HEADER = "mode den a signal reference sigma rho tau shift"
SIGNS = (-1, 1)
BASE = (28, -4, 65, 72)


def free(x, t, mode, tau=1, shift=0):
    if not mode:
        return np.full_like(x, 1j*tau, dtype=complex), np.zeros_like(x, dtype=complex)
    f, df = line.wave.bump(x+54-shift/8-t)
    c = np.exp(.6j*tau*f)
    return c, -.6j*tau*df*c


def launches():
    for mode in (0, 1):
        for n, a, amp, r, tau in product((28, 56), (-4, 4), (65, 72), SIGNS, SIGNS):
            yield (mode, n, a, amp, 137-amp, 1, r, tau, 0)
        for r, tau in product(SIGNS, repeat=2):
            yield (mode, *BASE, -1, r, tau, 0)
    for n, r, tau, shift in product((28, 56), SIGNS, SIGNS, SIGNS):
        yield (1, n, -4, 65, 72, 1, r, tau, shift)


def weights(records, mode, extra):
    b, dt = free(line.OBS[Y], 32, mode)
    omit = [b.imag]
    if mode and extra:
        omit += [b.real, -dt.imag]
    basis, _ = np.linalg.qr(np.column_stack(omit))
    profiles = []
    for r in (1, -1):
        actual = records[(mode, *BASE, 1, r, 1, 0)][0][2, Y].imag
        removed = actual-basis@(basis.T@actual)
        profiles.append(removed/line.norm(removed))
    direction = profiles[0]-profiles[1]
    direction -= basis@(basis.T@direction)
    return direction/line.norm(direction)


def propagate(method, key):
    mode, n, a, amp, ref, s, r, tau, shift = key
    y = method.prepare((0, n, a, amp, ref, s, r))
    y[2], y[5] = free(method.x, 0, mode, tau, shift)
    start = method.energy(y)
    edge = 0.
    for t in range(33):
        if t:
            for _ in range(8):
                method.advance(y)
        method.balance = max(method.balance, abs(method.energy(y)/start-1))
        far = y[:, method.edge_mask]
        c, velocity = free(method.x[method.edge_mask], t, mode, tau, shift)
        far[0] -= 1
        far[2] -= c
        far[5] -= velocity
        edge = max(edge, np.max(abs(far)))
    return y[:, ::method.stride].copy(), edge


def collect(level):
    method = line.Corridor(level)
    records = {k: propagate(method, k) for k in launches()}
    filters = {m: np.array([weights(records, m, extra) for extra in (False, True)])
               for m in (0, 1)}
    tests, controls = {}, {}
    symmetry = 0.
    for key, (state, edge) in records.items():
        mode, n, a, amp, ref, s, r, tau, shift = key
        other = records[(*key[:7], -tau, shift)][0].copy()
        blind = np.max(abs(abs(state[2])**2-abs(other[2])**2))
        carrier = np.max(abs(state[[1, 4]]-other[[1, 4]]))
        other[[2, 5]] = other[[2, 5]].conj()
        symmetry = max(symmetry, np.max(abs(state-other)))
        if s == -1:
            mirror = records[(*key[:5], 1, -r, tau, shift)][0].copy()
            mirror[[0, 3]] = mirror[[0, 3]].conj()
            symmetry = max(symmetry, np.max(abs(state-mirror)))
        c = state[2, Y]
        blank, _ = free(line.OBS[Y], 32, mode, tau, shift)
        read = filters[mode]*n**2/8
        offsets = np.exp(1j*np.radians([-1., 1.]))
        phased = read@(c[:, None]*offsets).imag
        tests[key] = (*list(read@c.imag), *phased.ravel())
        controls[key] = (blind, carrier, *list(read@blank.imag),
                         n*n*line.norm(c-blank), edge)
    worst_edge = max(v[-1] for v in controls.values())
    print("grid", method.size, "drift", method.balance, "edge", worst_edge,
          "symmetry", symmetry, "blind", max(v[0] for v in controls.values()),
          "carrier", max(v[1] for v in controls.values()), flush=True)
    assert method.balance < 1e-5 and worst_edge < 1e-6 and symmetry < 1e-7
    assert len(tests) == len(controls) == 88
    return tests, controls


def report(tests):
    for mode, offset in ((0, False), (1, False), (1, True)):
        group = [(k[5]*k[6]*k[7], v) for k, v in tests.items()
                 if k[0] == mode and bool(k[-1]) == offset and (offset or k[1:5] != BASE)]
        print("mode", mode, "offset", offset, "n", len(group), "correct",
              [sum((v[i] >= 0) == (p == 1) for p, v in group) for i in range(6)],
              "least abs", [min(abs(v[i]) for p, v in group) for i in range(6)])


def save(name, labels, data):
    with (ROOT/name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(HEADER.split()+labels.split())
        for k, v in sorted(data.items()):
            writer.writerow((*k, *(round(x*1e8) for x in v)))
    print(name, len(data))


if __name__ == "__main__":
    low, high = collect(1), collect(2)
    for coarse, fine in zip(low, high):
        error = max(abs(a-b)/max(1, abs(b)) for k in fine for a, b in zip(coarse[k], fine[k]))
        print("refinement", error)
        assert error < 1e-5
    assert all((a >= 0) == (b >= 0) for k in high[0] for a, b in zip(low[0][k], high[0][k]))
    report(high[0])
    save("tests.csv", "simple extra minus1 plus1 minus2 plus2", high[0])
    save("controls.csv", "blind carrier free1 free2 change edge", high[1])
