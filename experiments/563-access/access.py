"""Joint port probabilities for explicit detector branches and readouts."""

import csv
from math import cos, floor, pi, sin, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
PHASES = np.array([1, 1j, -1, -1j])


def near(x, y):
    assert np.max(np.abs(np.subtract(x, y))) < 1e-11, (x, y)


def tick(x):
    return floor(1e10*x+.5)


def unitary(gate):
    near(gate.conj().T @ gate, np.eye(len(gate)))
    return gate


def scan(a, b, ref=None):
    """Rows are reported outcomes. Columns are summed incoherently."""
    weights = np.sum(abs(a)**2+abs(b)**2, axis=1)/2
    z = np.sum(a.conj()*b, axis=1)
    near(weights.sum(), 1.)
    correction = np.ones(len(a), complex)
    if ref is not None:
        near(z.sum(), ref)
        np.divide(z.conj(), abs(z), out=correction, where=abs(z) > 0)
    near(abs(correction), 1.)
    ports = []
    for phi in PHASES:
        y = (phi*correction)[:, None]*b
        left = np.sum(abs(a+y)**2, axis=1)/4
        right = np.sum(abs(a-y)**2, axis=1)/4
        near(left+right, weights)
        near(left, (weights+(phi*correction*z).real)/2)
        ports.append(left.sum())
    p, q, r, s = ports
    visibility = abs((p-r)+1j*(q-s))
    if ref is None:
        near(visibility, abs(z.sum()))
    else:
        near(visibility, sum(abs(z)))
        near(q, s)
    return visibility


def optimal(a, b):
    ref = np.vdot(a, b)
    near(np.vdot(a, a), 1)
    near(np.vdot(b, b), 1)
    rho0, rho1 = a.T @ a.conj(), b.T @ b.conj()
    D = sum(abs(np.linalg.eigvalsh(rho1-rho0)))/2
    T = b @ a.conj().T
    left, values, right_h = np.linalg.svd(T)
    correction = unitary(right_h.conj().T @ left.conj().T)
    # Orthonormalize within repeated eigenspaces too.
    _, columns = np.linalg.eig(correction)
    basis, _ = np.linalg.qr(columns)
    read = unitary(basis.conj().T)
    diagonal = read @ correction @ basis
    near(diagonal, np.diag(np.diag(diagonal)))
    best = scan(read @ a, read @ b, ref)
    near(best, values.sum())
    assert 1-D-1e-11 <= best and best*best+D*D <= 1+1e-11
    return scan(a, b), D, best


def copy_first(matrix, d):
    # Controlled addition into a fresh blank B digit gives B' = A1.
    state = matrix.reshape(d, d, -1)
    out = np.zeros((*state.shape, d), complex)
    for first in range(d):
        out[first, :, :, first] = state[first]
    return out.reshape(d*d, -1)


def sign_read(matrix, swap, flip):
    pos = (matrix+swap @ matrix)/2
    neg = (matrix-swap @ matrix)/2
    near(np.vdot(pos, neg), 0.)
    rows = np.stack([pos.ravel(), neg.ravel()])
    # Keep the noise bit in distinct columns even if reports coincide.
    return np.hstack([sqrt(1-flip)*rows, sqrt(flip)*rows[::-1]])


def twins(d, t, H):
    h = H/100
    theta = pi*t/12
    eye = np.eye(d*d, dtype=complex)
    swap = eye.reshape(d, d, -1).swapaxes(0, 1).reshape(d*d, -1)
    gate = unitary(cos(theta)*eye+1j*sin(theta)*swap)
    a = np.kron(eye/d, [1., 0.])
    b = np.kron(gate @ (eye/d), [h, sqrt(1-h*h)])
    ref = np.vdot(a, b)
    unread, D, best = optimal(a, b)
    aligned = scan(a, b, ref)
    read = unitary(np.kron(np.eye(d), np.fft.fft(np.eye(d))/sqrt(d)))
    fourier = scan(read @ a, read @ b, ref)
    signs = [scan(sign_read(a, swap, p), sign_read(b, swap, p), ref)
             for p in (0., .1, .25, .5)]
    uncopy, score, copied = optimal(copy_first(a, d), copy_first(b, d))
    near(unread, uncopy)
    obs = (unread, D, best, aligned, fourier, *signs, copied, score)
    return d, t, H, *map(tick, obs)


def control(code, j):
    x = j/10
    if code == 0:
        a = np.diag([sqrt(1-x), sqrt(x), 0.]).astype(complex)
        b = np.diag([1j*sqrt(1-x), 0., sqrt(x)])
    else:
        a = np.array([[2, 1j], [1, 3]])/sqrt(15)
        b = np.array([[1, 1j*x], [1, 2]])/sqrt(6+x*x)
        p, q = a.T @ a.conj(), b.T @ b.conj()
        assert np.linalg.norm(p @ q-q @ p) > 1e-11
    unread, D, best = optimal(a, b)
    upper = sqrt(1-D**2)
    return code, j, *map(tick, (unread, D, best, 1-D, upper))


def write(name, columns, rows):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)
    print(name, len(rows))


if __name__ == "__main__":
    main = [twins(d, t, H) for d in (2, 3, 4) for t in range(7) for H in (0, 60, 100)]
    extra = [control(code, j) for code in (0, 1) for j in range(1, 10)]
    write("tests.csv", "d t H unread D best aligned fourier sign p10 p25 p50 copy Dcopy", main)
    write("controls.csv", "code j unread D best lower upper", extra)
