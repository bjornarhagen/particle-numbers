"""Verify both branches and report every test, including failed predictions."""
from collections import Counter
import csv
from math import asin, isclose, isfinite, sin, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"16-profiles"))
import profiles as p


GRIDS = ((.25, 128, .1), (.125, 128, .05))
COUPLINGS = (4.45, 4.5, 4.55)
NAMES = ("charge", "frequency", "unequal")
PROBES = np.geomspace(.0002, .0064, 9)


def determinant(r, f, w, dt, phase):
    """Independent basis: real field, rotating complex field and its conjugate."""
    u, v = f
    h, g = r[0], p.G
    theta = 2*asin(w*dt/2)
    shifts = np.array([phase, theta+phase, theta-phase])
    time = (2*np.sin(shifts/2)/dt)**2
    a, b = 3*u*u+g*v*v-1, g*u*v
    c, d = 1-g*(1-u*u)+32*v*v, 16*v*v
    matrix = np.array([[a, b, b], [2*b, c, d], [2*b, d, c]])
    blocks = np.moveaxis(matrix, 2, 0)*h**2+np.diag(2-h**2*time)
    # Each Schur complement contributes its determinant. Retain only the
    # complex phase of their product so a long chain cannot overflow.
    inverse, sign = 0., 1.
    for block in blocks:
        reduced = block-inverse
        value = np.linalg.det(reduced)
        sign *= value/abs(value)
        inverse = np.linalg.inv(reduced)
    assert abs(sign.real) > .99
    return sign.real


def bracket(r, seed, w, dt, q, phase):
    def changes_sign(f):
        values = [determinant(r, f, w, dt, phase*factor) for factor in (.999997, 1.000003)]
        return values[0]*values[1] < 0

    f = p.solve(r, w, seed)
    initial = changes_sign(f)
    # A tiny stationary residual can move the nearly neutral phase eigenvalue.
    for _ in range(2):
        f = f+p.linear(r, f, w, p.force(r, f, w))
    theta = 2*asin(w*dt/2)
    norm = 4*np.pi*r[0]*np.sum((r*f[1])**2)
    assert abs(norm*sin(theta)/dt-q) < 1e-7
    assert changes_sign(f), (p.G, r[0], w, phase)
    return initial


def read():
    data = {}
    text = {"pairing", "state_c", "state_d", "probes_c", "probes_d"}
    with (HERE/"rates.csv").open() as file:
        for raw in csv.DictReader(file):
            values = {k: float(v) for k, v in raw.items() if k not in text and v}
            assert all(isfinite(x) for x in values.values())
            row = {**values, **{k: raw[k] for k in text}}
            g, h, width, dt, j = (row[s] for s in ("g", "h", "width", "dt", "j"))
            key = g, (h, width, dt), j, row["pairing"]
            assert key not in data
            data[key] = row
    assert data.keys() == {(g, grid, j, name) for g in COUPLINGS for grid in GRIDS
                           for j in range(3, 9) for name in NAMES}
    return data


def check_branch(row, side, rate, sign):
    counts = list(map(int, row["probes_"+side].split()))
    status = row["state_"+side]
    assert status in ("ok", "scan", "count", "pivot", "stationary")
    assert (status == "ok") == (rate in row)
    if status == "stationary":
        assert not counts and "w"+side not in row and "q"+side not in row
        return
    w, q = row["w"+side], row["q"+side]
    assert sign*(w-row["w_fold"]) > 0 and row["residual_"+side] < 1e-10
    if row["pairing"] == "frequency":
        assert isclose(abs(w-row["w_fold"]), sqrt(row["delta"]/row["a"]))
    else:
        multiple = 4 if side == "d" and row["pairing"] == "unequal" else 1
        assert abs(q-row["q_fold"]-multiple*row["delta"]) < 1e-11
    if status == "pivot":
        assert len(counts) <= 9
        return
    assert len(counts) == 9
    i = counts.count(1)
    crossed = 0 < i < 9 and counts == [1]*i+[1-sign]*(9-i)
    assert crossed == (status != "scan")
    if status == "ok":
        assert PROBES[i-1] < row[rate] < PROBES[i]


def check_grid(data, g, grid):
    h, width, dt = grid
    r = p.interior(h, width)
    seed = p.solve(r, .988)
    fold = data[g, grid, 3, "charge"]
    a, b = fold["a"], fold["b"]
    assert .988 < fold["w_fold"] < .993 and a > 0
    differences = []
    misses = set()
    for j in range(3, 9):
        for name in NAMES:
            row = data[g, grid, j, name]
            assert row["delta"] == 4.**-j
            assert all(row[k] == fold[k] for k in ("w_fold", "q_fold", "a", "b"))
            check_branch(row, "c", "sigma", -1)
            check_branch(row, "d", "growth", 1)
            if name == "frequency" and j >= 7 and "qd" in row and "qc" in row:
                z = (row["wd"]-row["wc"])/2
                differences.append(np.array([(row["qd"]+row["qc"]-2*row["q_fold"])/(2*z*z),
                                             (row["qd"]-row["qc"])/(2*z**3)]))
            if "sigma" not in row or "growth" not in row:
                assert "ratio" not in row and "correction" not in row
                continue
            ratio = row["growth"]/row["sigma"]
            assert isclose(ratio, row["ratio"])
            if name != "unequal":
                assert isclose(row["correction"], (1-ratio)/sqrt(row["delta"]))
            else:
                assert "correction" not in row
            if j >= 7:
                if not bracket(r, seed, row["wc"], dt, row["qc"], row["sigma"]*dt):
                    misses.add(row["wc"])
                if not bracket(r, seed, row["wd"], dt, row["qd"], -1j*row["growth"]*dt):
                    misses.add(row["wd"])
    if len(differences) == 2:
        # Independent finite differences of charge rather than its derivative.
        direct = (4*differences[1]-differences[0])/3
        np.testing.assert_allclose(direct, [a, b], rtol=.003)
    return len(misses)


def report(data, misses):
    passed, total = Counter(), Counter()

    def score(name, result):
        total[name] += 1
        passed[name] += int(result)

    for (g, grid, j, name), row in data.items():
        found = "ratio" in row
        score("pair found", found)
        if name == "charge":
            score("below one", found and row["ratio"] < 1)
        if j < 7:
            continue
        if name == "unequal":
            score("unequal", found and abs(row["ratio"]-sqrt(2)) < .015)
        else:
            score(name, found and abs(row["ratio"]-1) < .01)
        if name == "charge":
            score("3/8", found and abs(row["correction"]-.375) < .005)
            other = data[g, grid, j, "frequency"]
            predicted = row["b"]/(2*row["a"]**1.5)
            score("difference", found and "correction" in other and
                  abs(row["correction"]-other["correction"]-predicted) < .02)
    print("46   Verified radial data. Counts meeting each rule were " +
          ", ".join(f"{label} {passed[label]}/{n}" for label, n in total.items()) +
          f". Skipping stationary refinement missed {misses} distinct brackets.")


def check():
    data = read()
    old = p.G
    misses = 0
    try:
        for g in COUPLINGS:
            p.G = g
            for grid in GRIDS:
                misses += check_grid(data, g, grid)
    finally:
        p.G = old
    report(data, misses)


if __name__ == "__main__":
    check()
