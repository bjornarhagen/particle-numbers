"""Explicit pure vectors, including separate unnormalized measurement branches."""

import csv
from math import floor, hypot, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
H = np.array([[1., 1.], [1., -1.]])/sqrt(2)
SCANS = np.array([1., 1j, -1., -1j])


def near(x, y):
    assert np.max(np.abs(np.subtract(x, y))) < 1e-11, (x, y)


def tick(x):
    return floor(1e10*x+.5)


def pair(r):
    return sqrt((1+r)/2), sqrt((1-r)/2)


def make_gates(m, r):
    c, s = pair(r)
    mark = np.array([[c, -s, 0, 0], [s, c, 0, 0],
                     [0, 0, c, s], [0, 0, -s, c]])
    couple = [((0, j), mark) for j in range(1, m+1)]
    concentrate = []
    for j in range(1, m):
        p, q = pair(r**j)
        rotate = np.eye(4)
        for axes, x, y in [([0, 3], p*c, q*s), ([2, 1], q*c, p*s)]:
            if length := hypot(x, y):
                rotate[np.ix_(axes, axes)] = np.array([[x, y], [-y, x]])/length
        concentrate.append(((1, j+1), rotate))
    flip = np.eye(4)[[0, 1, 3, 2]]
    spread = [((1, j), flip) for j in range(2, m+1)]
    for axes, gate in couple+concentrate+spread:
        near(gate.T @ gate, np.eye(4))
    return couple, concentrate, spread


def apply(state, gates, undo=False):
    norm = np.vdot(state, state)
    for axes, gate in (reversed(gates) if undo else gates):
        dest = tuple(range(len(axes)))
        source = np.moveaxis(state, axes, dest)
        flat = source.reshape(len(gate), -1)
        out = (gate.conj().T if undo else gate) @ flat
        state = np.moveaxis(out.reshape(source.shape), dest, axes)
    near(np.vdot(state, state), norm)
    return state


def ports(states):
    # Joint weights at port 0, allowing only a subset of the branches.
    scan = np.zeros(4)
    norm = 0.
    for state in states:
        a, b = state.reshape(2, -1)
        phase = SCANS[:, None]*b
        p = np.sum(abs(a+phase)**2, axis=1)/2
        q = np.sum(abs(a-phase)**2, axis=1)/2
        weight = np.vdot(state, state).real
        near(p+q, weight)
        norm += weight
        scan += p
    near(scan, (norm+SCANS.real*(scan[0]-scan[2]))/2)
    return norm, scan


def path(states):
    norm, scan = ports(states)
    near(norm, 1.)
    xy = [state.reshape(2, -1) for state in states]
    rho = sum(a @ a.conj().T for a in xy)
    near(np.diag(rho), .5)
    near(scan, .5+(SCANS*rho[1, 0]).real)
    return abs(scan[0]-scan[2]), np.trace(rho @ rho).real


def score(states, k):
    # The two path rows have squared norm 1/2 over all branches.
    # The omitted factor 2 on calibration cancels the half trace norm.
    diff = np.zeros((1 << k, 1 << k), complex)
    for state in states:
        a, b = state.reshape(2, 1 << k, -1)
        diff += a @ a.conj().T - b @ b.conj().T
    near(np.trace(diff), 0.)
    return sum(abs(np.linalg.eigvalsh(diff)))


def xscore(state, k, parity=False):
    outcome = apply(state, [((j,), H) for j in range(1, k+1)])
    block = outcome.reshape(2, 1 << k, -1)
    prob = np.sum(abs(block)**2, axis=2)
    near(prob.sum(axis=1), .5)
    bias = 0.
    for word, (p, q) in enumerate(prob.T):
        w = word.bit_count()
        decision = (-1)**w if parity else np.sign(k-2*w)
        bias += decision*(p-q)
    return bias


def split(state, k):
    # Retain even and odd Z groups. For k=1 this is the unread
    # projective measurement when we sum over both branches.
    prefix = state.reshape(2, 1 << k, -1)
    masks = np.array([u.bit_count() % 2 for u in range(1 << k)])
    return [(prefix*(masks == b)[None, :, None]).reshape(state.shape)
            for b in (0, 1)]


def eraser(state, k):
    even, odd = split(state, k)
    a, pos = ports([even])
    b, neg = ports([odd])
    near(a+b, 1.)
    near(pos+neg, ports([state])[1])
    odd[1] *= -1
    fixed, _ = path([even, odd])
    plus, minus = pos[0]-pos[2], neg[0]-neg[2]
    near(fixed, plus-minus)
    return a, plus, minus, fixed


def launch_probability(initial, states):
    return sum(abs(np.vdot(initial, state))**2 for state in states)


def trial(m, R):
    r = R/100
    initial = np.zeros((2,)*(m+1), complex)
    initial.reshape(2, -1)[:, 0] = 1/sqrt(2)
    couple, concentrate, spread = make_gates(m, r)
    record = apply(initial, couple)
    single = apply(record, concentrate)
    encoded = apply(single, spread)
    vis, purity = path([record])
    c, s = pair(r**m)
    for state, label in [(single, 1 << (m-1)), (encoded, (1 << m)-1)]:
        expected = np.zeros((2, 1 << m))
        expected[:, 0] = c
        expected[:, label] = (s, -s)
        near(state.reshape(expected.shape), expected/sqrt(2))
        near(path([state]), (vis, purity))

    tests = []
    for k in range(m+1):
        D = score([record], k)
        majority = xscore(record, k)
        undone = apply(record, couple[:k], undo=True)
        undo = path([undone])[0]
        groups = eraser(record, k)
        hidden = score([encoded], k)
        values = (vis, purity, D, majority, undo, *groups, hidden)
        tests.append((m, R, k, *map(tick, values)))

    gates = couple+concentrate+spread
    clean = apply(encoded, gates, undo=True)
    near(clean, initial)
    noisy = split(encoded, 1)
    remaining = score(noisy, m)
    near(path(noisy), path([encoded]))
    back = [apply(branch, gates, undo=True) for branch in noisy]
    controls = (score([single], 1), xscore(encoded, m, parity=True),
                eraser(encoded, 1)[-1], launch_probability(initial, [clean]),
                remaining, path(noisy)[0], path(back)[0],
                launch_probability(initial, back))
    return tests, (m, R, *map(tick, controls))


def write(name, columns, rows):
    with (ROOT/name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(columns.split())
        table.writerows(rows)
    print(name, len(rows))


if __name__ == "__main__":
    tests, controls = [], []
    for m in (1, 2, 3, 4, 5, 8):
        for R in (0, 60, 80, 95, 100):
            record, control = trial(m, R)
            tests.extend(record)
            controls.append(control)
    write("tests.csv", "m R k V purity D majority undo even plus minus corrected spread", tests)
    write("controls.csv", "m R first parity one clean lost V back launch", controls)
