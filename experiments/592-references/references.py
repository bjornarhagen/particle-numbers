"""Finite phase reference discrimination by sectors and a neutral pointer."""

import csv
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SCALE = 10**36


def sectors(total, m, j):
    # Gaussian integer coefficients by grouping the signal count mod four.
    n = total-m
    for k in range(total+1):
        counts = [0]*4
        for b in range(max(0, k-m), min(n, k)+1):
            counts[j*b % 4] += comb(m, k-b)*comb(n, b)
        norm = (counts[0]-counts[2])**2+(counts[1]-counts[3])**2
        yield sum(counts), norm


def bounds(total, m, j):
    a = Q(0)
    lower = upper = SCALE*2**total
    for weight, norm in sectors(total, m, j):
        a += Q(norm, weight)
        radicand = SCALE**2*(weight*weight-norm)
        root = isqrt(radicand)
        upper -= root
        lower -= root+(root*root != radicand)
    a /= 2**total
    divisor = 2**(total+1)
    return a, lower//divisor, -(-upper//divisor)


def search():
    for total in range(1, 65):
        intervals = {}
        for m in range(total+1):
            for j in (1, 2):
                a, lo, hi = bounds(total, m, j)
                intervals[m, j] = lo, hi
                if total <= 16 or total in (24, 32, 48, 64):
                    yield total, m, j, a.numerator, a.denominator, lo, hi
        for j in (1, 2):
            best = intervals[total//2, j]
            for m in range(total+1):
                if abs(total-2*m) <= 1:
                    assert intervals[m, j] == best
                else:
                    assert intervals[m, j][0] > best[1]


def tail():
    margins = []
    for total in range(65, 256):
        m = total//2
        a = sum(Q(u, w) for w, u in sectors(total, m, 1))
        b = sum(Q(u*u, w**3) for w, u in sectors(total, m, 1))
        other = sum(Q(u, w) for w, u in sectors(total, m-1, 1))
        margins.append(((other-a-b)/a, total))
    assert min(margins)[0] > 0
    margin, total = min(margins)
    print("Minimum relative tail gap", float(margin), "at", total)


def joint(total, m, j):
    n = total-m
    dim = 2**total
    number = np.array([x.bit_count() for x in range(dim)])
    signal = np.array([(x % 2**n).bit_count() for x in range(dim)])
    same = number[:, None] == number[None, :]
    offset = np.array([1j**(j*k % 4) for k in signal])
    rho0 = same/dim
    rho1 = rho0*np.outer(offset, offset.conj())
    delta = rho1-rho0

    def optimal(difference):
        return .5-.25*np.abs(np.linalg.eigvalsh(difference)).sum()

    independent = optimal(delta*(signal[:, None] == signal[None, :]))
    reduced = delta.reshape(2, dim//2, 2, dim//2)
    lost_ref = optimal(np.trace(reduced, axis1=0, axis2=2)) if m else None
    reduced = delta.reshape(dim//2, 2, dim//2, 2)
    lost_signal = optimal(np.trace(reduced, axis1=1, axis2=3)) if n else None

    eigenvalues, vectors = np.linalg.eigh(delta)
    positive = vectors[:, eigenvalues > 1e-10]
    p = positive@positive.conj().T
    rest = np.eye(dim)-p
    u = np.block([[rest, p], [p, rest]])
    assert np.max(np.abs(u@u.conj().T-np.eye(2*dim))) < 1e-11
    charge = np.tile(number, 2)
    assert np.max(np.abs((charge[:, None]-charge[None, :])*u)) < 1e-11
    error = coherent = dephased = 0.
    for label, rho in enumerate((rho0, rho1)):
        start = np.kron([[1, 0], [0, 0]], rho)
        joint = u@start@u.conj().T
        born = np.trace(joint[dim:, dim:]).real
        error += .5*(born if not label else 1-born)
        # Sum of projectors onto the prepared pure ray in each sector.
        returned = rho/np.abs(rho).sum(axis=1, keepdims=True)
        for lost in (False, True):
            if lost:
                joint[:dim, dim:] = 0
                joint[dim:, :dim] = 0
            undo = u.conj().T@joint@u
            assert abs(np.trace(undo[dim:, dim:])) < 1e-11
            survival = np.trace(returned@undo[:dim, :dim]).real
            again = u@undo@u.conj().T
            assert abs(np.trace(again[dim:, dim:])-born) < 1e-11
            if lost:
                dephased += .5*survival
            else:
                assert np.max(np.abs(undo-start)) < 1e-11
                coherent += .5*survival
    return [int(round(x*1e12)) if x is not None else -1
            for x in (error, independent, coherent, dephased, lost_ref, lost_signal)]


def controls():
    for total in range(1, 7):
        for m in range(total+1):
            for j in (1, 2):
                yield total, m, j, *joint(total, m, j)


def save(file, headers, rows, count):
    data = list(rows)
    assert len(data) == count
    with (ROOT/file).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(headers.split())
        writer.writerows(data)
    print(file, len(data), data[0], data[-1])


if __name__ == "__main__":
    tail()
    save("tests.csv", "N m j num den lower upper", search(), 648)
    save("controls.csv", "N m j error separate coherent dephased dropRef dropSignal",
         controls(), 54)
