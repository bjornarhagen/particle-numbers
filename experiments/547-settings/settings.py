"""Measurement settings on two qubits and two separated classical records."""

import csv
from cmath import exp
from itertools import product
from math import atan, cos, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
Q = sqrt(.5)
TOL = 1e-12
N = 10**12
SIGNS = (1, -1)
BITS = (0, 1)
SETTINGS = tuple(product(BITS, repeat=2))
OUTCOMES = tuple(product(SIGNS, repeat=2))
TEST = ("case k j x00 x01 x10 x11 y00 y01 y10 y11 "
        "z00 z01 z10 z11").split()
CONTROL = "case k g64 d keep e00 e01 e10 e11 s".split()


def source(name, study, table):
    path = ROOT/name
    if not path.exists():
        path = ROOT.parent/study/table
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def path_axis(phi):
    return [(Q, sign*Q*exp(-1j*phi)) for sign in SIGNS]


def detector_axis(angle):
    # Eigenvectors of cos(angle) Z + sin(angle) Y.
    a, b = cos(angle/2), 1j*sin(angle/2)
    return [(a, b), (b, a)]


X, Y, Z = path_axis(0), path_axis(-pi/2), detector_axis(0)


def prepare(case, theta):
    # Incoherent components are scaled by square roots of their weights.
    c, s = cos(theta/2), sin(theta/2)
    if case == 0:
        return [(Q*c, Q*s, Q*c, -Q*s)]
    if case == 1:
        return [(Q*c, 0., Q*c, 0.), (0., Q*s, 0., -Q*s)]
    return [(.5*c, .5*s, .5*c, -.5*s), (-.5*s, .5*c, .5*s, .5*c)]


def projected(ensemble, axis_a, axis_b):
    probs = []
    for left, right in product(axis_a, axis_b):
        row = [(x*y).conjugate() for x, y in product(left, right)]
        p = sum(abs(sum(b*v for b, v in zip(row, psi)))**2 for psi in ensemble)
        probs.append(p)
    assert abs(sum(probs)-1) < TOL
    return probs


def check_local(probs):
    # Check each one-party marginal for every remote setting.
    for keys, group in ((0, (0, 1)), (1, (0, 2))):
        for own in {z[keys] for z in probs}:
            values = [sum(row[i] for i in group)
                      for z, row in probs.items() if z[keys] == own]
            assert max(values)-min(values) < TOL
    assert all(abs(sum(p)-1) < TOL for p in probs.values())


def scaled(values):
    return [round(x*N) for x in values]


def chsh(index, weights):
    # Each setting has prior 1/4. Check retained fractions before conditioning.
    counts = [4*sum(weights[z]) for z in SETTINGS]
    assert max(counts)-min(counts) < TOL and min(counts) > 0
    keep = counts[0]
    if index[0] != 6:
        assert abs(keep-1) < TOL
    norm = {z: [4*x/keep for x in weights[z]] for z in SETTINGS}
    check_local(norm)
    if index[0] == 6:
        assert all(abs(v[0]+v[1]-.5)+abs(v[0]+v[2]-.5) < TOL for v in norm.values())
    e = [sum(a*b*w for (a, b), w in zip(OUTCOMES, norm[z])) for z in SETTINGS]
    score = e[0]+e[1]+e[2]-e[3]
    if index[0] in (1, 2, 3, 4, 5):
        assert abs(score) <= 2+TOL
    return [*index, *scaled([keep, *e, score])]


def quantum():
    ref = source("544-tests.csv", "544-eraser", "tests.csv")
    assert len(ref) == 144
    scans, scores = [], []
    for case, k in product(range(3), range(9)):
        theta = k*pi/16
        state = prepare(case, theta)
        scan = {(j, i): projected(state, path_axis(j*pi/8), basis)
                for j in range(16) for i, basis in enumerate((X, Y, Z))}
        check_local(scan)
        for j in range(16):
            results = scaled([v for i in range(3) for v in scan[j, i]])
            scans.append([case, k, j, *results])
            if case != 2:
                old = ref[16*k+j]
                assert [int(old[u]) for u in ("case", "k", "j")] == [0, k, j]
                assert abs(sum(scan[j, 0][:2])-int(old["port"])/N) < TOL
                for label, x in zip(TEST[3:], results):
                    if label[0] in "xz":
                        assert abs(x-int(old[label])) <= 1
        alpha = atan(sin(theta))
        probs = {}
        for x, y in SETTINGS:
            row = projected(state, (X, Y)[x], detector_axis(SIGNS[y]*alpha))
            probs[x, y] = [p/4 for p in row]
        scores.append(chsh((case, k, -1, -1), probs))
    return scans, scores


def local_table(trials, a_read, b_read):
    weights = {z: [0.]*4 for z in SETTINGS}
    filtered = {z: [0.]*4 for z in SETTINGS}
    lost = 0.
    for source_state, (x, y) in product(trials, SETTINGS):
        w = 1/(len(trials)*4)
        a = a_read(x, source_state[0])
        b = b_read(y, source_state[1])
        if a is None or b is None:
            lost += w
        else:
            filtered[x, y][OUTCOMES.index((a, b))] += w
        weights[x, y][OUTCOMES.index((a or 1, b or 1))] += w
    assert abs(lost+sum(map(sum, filtered.values()))-1) < TOL
    return weights, filtered, lost


def classical():
    def sign(value):
        return 1 if value >= 0 else -1

    def signal(x, state):
        return sign(state[x])

    def detector(y, state):
        charge_bin, delta = state
        return sign(delta-550000) if y else charge_bin

    raw = source("545-controls.csv", "545-detector", "controls.csv")
    selected = [r for r in raw if int(r["mode"]) == 1]
    assert len(selected) == 80
    scores, pooled = [], []
    for row in selected:
        left = (int(row["cos"]), int(row["sin"]))
        right = int(row["delta"])
        trials = [((left[0], z*left[1]), (z, right)) for z in SIGNS]
        pooled.extend(trials)
        weights, _, lost = local_table(trials, signal, detector)
        assert lost == 0
        scores.append(chsh((3, -1, int(row["g64"]), int(row["d"])), weights))
    weights, _, lost = local_table(pooled, signal, detector)
    assert lost == 0
    scores.append(chsh((4, -1, -1, -1), weights))
    return scores


def rejection():
    def read(side, setting, state):
        restricted, target, q = state
        if side == restricted:
            return q if setting == target else None
        return q*(-1)**(target*setting)

    trials = [(t, t) for t in product(BITS, BITS, SIGNS)]
    all_rows, kept, rejected = local_table(trials, lambda x, t: read(0, x, t),
                                          lambda y, t: read(1, y, t))
    assert rejected == .5
    return [chsh((5, -1, -1, -1), all_rows), chsh((6, -1, -1, -1), kept)]


if __name__ == "__main__":
    tests, controls = quantum()
    controls += classical()+rejection()
    for name, header, rows in (("tests.csv", TEST, tests), ("controls.csv", CONTROL, controls)):
        with (ROOT/name).open("w", newline="") as handle:
            out = csv.writer(handle, lineterminator="\n")
            out.writerow(header)
            out.writerows(rows)
        print(name, len(rows), "rows")
    print("CHSH at full coupling, pooled classical, all, kept",
          [controls[i][-1]/N for i in (8, 17, 26, -3, -2, -1)])
