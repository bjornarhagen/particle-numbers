"""Apply the pair gates by three routes, then compare whole states."""

import csv
import platform
from math import sqrt
from pathlib import Path
from statistics import median
from time import perf_counter_ns

import numpy as np

ROOT = Path(__file__).resolve().parent
TOL = 1e-11


def dense(m, k, b):
    d = 1 << m
    c, s = sqrt(1-1/b), -1j*sqrt(1/b)
    state = np.zeros((d, d), dtype=np.complex128)
    state[0, 0] = 1
    labels = np.arange(d)
    writes = 0
    for j in range(k):
        flip = labels ^ (1 << j)
        state = c*state+s*state[flip[:, None], flip[None, :]]
        writes += state.size
    for j in range(m):
        block = state.reshape(-1, 2, 1 << j, d)
        x = block[:, 0].copy()
        block[:, 0] = x+block[:, 1]
        block[:, 1] = x-block[:, 1]
        writes += state.size
    state /= sqrt(d)
    return state, writes


def modes(m, k, b):
    d = 1 << m
    c, s = sqrt(1-1/b), -1j*sqrt(1/b)
    indices = np.zeros(1, dtype=np.int64)
    values = np.ones(1, dtype=np.complex128)
    writes = 0
    # The new pair is always empty. These two branches cannot overlap.
    for j in range(k):
        indices = np.concatenate((indices, indices | ((d+1) << j)))
        values = np.concatenate((c*values, s*values))
        writes += len(values)
    # Each occupied B label fixes A before mixing. Each new bit doubles
    # the list without any duplicate labels in this particular circuit.
    for j in range(m):
        bit = d << j
        low = indices & ~bit
        signs = np.where(indices == low, 1, -1)
        indices = np.concatenate((low, low | bit))
        values = np.concatenate((values, signs*values))
        writes += len(values)
    values /= sqrt(d)
    result = np.zeros(d*d, dtype=np.complex128)
    result[indices] = values
    return result.reshape(d, d), writes


def pairs(m, k, b):
    c, s = sqrt(1-1/b), -1j*sqrt(1/b)
    parts = np.zeros((m, 2, 2), dtype=np.complex128)
    parts[:, 0, 0] = 1
    parts[:k] = c*parts[:k]+s*parts[:k, ::-1, ::-1]
    writes = parts[:k].size
    x = parts[:, 0].copy()
    parts[:, 0] = x+parts[:, 1]
    parts[:, 1] = x-parts[:, 1]
    writes += parts.size
    result = np.ones((1, 1), dtype=np.complex128)
    for z in reversed(parts):
        result = np.kron(result, z)
        writes += result.size
    result /= sqrt(1 << m)
    return result, writes


METHODS = (dense, modes, pairs)


def chain(order, k):
    active = set()
    slots = 0
    peak = 1
    for label in order:
        prev = 1 << len(active)
        if label < k:
            active.symmetric_difference_update({label})
        nxt = 1 << len(active)
        peak = max(peak, nxt)
        slots += 2*prev*nxt
    assert not active
    return slots, peak


def truncate(state, columns, denominator):
    data = state if columns else state.reshape(1, -1)
    weights = np.sum(np.abs(data)**2, axis=0)
    order = np.argsort(-weights, kind="stable")
    cumulative = np.cumsum(weights[order])
    budget = int(np.searchsorted(cumulative, .99))+1
    kept = order[:budget]
    approx = np.zeros_like(data)
    approx[:, kept] = data[:, kept]
    approx /= sqrt(float(np.sum(np.abs(approx)**2)))
    overlap = float(abs(np.sum(data.conjugate()*approx))**2)
    if budget > 1:
        assert cumulative[budget-2] < .99
    assert overlap >= .99-TOL
    # Here the exact overlaps are dyadic. Recover the numerator from the
    # measured value before rounding half-way cases to millionths.
    ticks = round(overlap*denominator)
    assert abs(overlap*denominator-ticks) < .1
    assert abs(overlap-ticks/denominator) < TOL
    return budget, (2*ticks*10**6+denominator)//(2*denominator)


def distance(x, y):
    return float(np.sqrt(np.sum(np.abs(x-y)**2)))


def study():
    rows = []
    worst = 0.
    for m in (4, 6, 8):
        d = 1 << m
        for k in range(m+1):
            blocked, peak = chain(list(range(m))*2, k)
            inter, local_peak = chain([a//2 for a in range(2*m)], k)
            assert local_peak <= 2
            for b in (2, 16):
                x = dense(m, k, b)[0]
                for method in (modes, pairs):
                    worst = max(worst, distance(x, method(m, k, b)[0]))
                count = int(np.count_nonzero(x))
                gram = x.conjugate().T @ x
                diagonal = np.diag(gram)
                assert np.max(np.abs(gram-np.diag(diagonal))) < TOL
                assert abs(diagonal.sum()-1) < TOL
                rank = int(np.count_nonzero(diagonal))
                assert rank == peak
                bits = (128+2*m)*count+2*m+1
                r99, f1 = truncate(x, True, b**k)
                k99, f2 = truncate(x, False, b**k*d)
                rows.append((m, k, b, d*d, count, bits, rank, 2*d*rank, 4*m,
                             blocked, inter, r99, k99, f1, f2))
    print("largest norm difference", worst)
    assert worst < TOL
    return rows


def timings():
    rows = []
    for m in (4, 6, 8):
        for k in (0, m//2, m):
            samples = [[] for _ in METHODS]
            reference = None
            for method in METHODS:
                result, _ = method(m, k, 16)
                if reference is None:
                    reference = result
                assert distance(reference, result) < TOL
                del result
            for cycle in range(9):
                for position in range(3):
                    index = (cycle+position) % 3
                    method = METHODS[index]
                    start = perf_counter_ns()
                    result, writes = method(m, k, 16)
                    elapsed = perf_counter_ns()-start
                    assert elapsed > 0 and distance(reference, result) < TOL
                    del result
                    rows.append((m, k, cycle, position, index, writes, elapsed))
                    samples[index].append(elapsed)
            print("m,k", m, k, "ns [min,median,max]",
                  [(min(s), median(s), max(s)) for s in samples])
    return rows


if __name__ == "__main__":
    print(platform.system(), platform.machine(), "Python", platform.python_version(),
          "NumPy", np.__version__)
    tests = study()
    controls = timings()
    head = ("m k b dense modes wave_bits rank factors pairs blocks interleaved "
            "r99 K99 F_rank F_modes")
    timing = "m k round position method writes ns"
    for file, fields, rows in (("tests.csv", head, tests), ("controls.csv", timing, controls)):
        with (ROOT/file).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(rows)
        print(file, len(rows))
