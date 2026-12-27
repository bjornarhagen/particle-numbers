"""Stress the continuum speed predictions from 33 with a different integrator."""
from concurrent.futures import ThreadPoolExecutor
import csv
import ctypes as C
import os
from pathlib import Path
import subprocess

import numpy as np


HERE = Path(__file__).resolve().parent
FRACTIONS = (0., -.4, .4, -.48, .48, -.52, .52, -.65, .65)
KEY = "h dt width duration half_gap target low high fraction speed"
FIELDS = ("energy error hits240 outcome240 hits420 count6 t4 t5 t6 t12 return_time "
          "late_count6 late_t6 late_t12 passages extensions")
STENCIL = np.array([8064., -1008., 128., -9.])
A, B, D = .78451361047755674, .23557321335935821, -1.1776799841788703
STAGES = np.array([A, B, D, 1-2*(A+B+D), D, B, A])


def predictions(path):
    with path.open() as file:
        edges = {(float(r["h"]), int(r["outcome"])): np.array([float(r["low"]), float(r["high"])])
                 for r in csv.DictReader(file)}
    # Identical basis to 33, evaluated at zero spacing. No new measurements.
    basis = np.array([[1., h**4, h**6] for h in (1., .5, .25)])
    return {n: np.linalg.solve(basis, [edges[h, n] for h in (.125, .0625, .03125)])[0]
            for n in range(4, 8)}


def cases(edges):
    for h, gap, targets, fractions in ((1/32, 8, range(4, 8), FRACTIONS),
                                        (1/32, 10, range(4, 8), (0.,)),
                                        (1/48, 8, (7,), FRACTIONS)):
        for n in targets:
            low, high = edges[n]
            for offset in fractions:
                speed = .5*(low+high)+offset*(high-low)
                yield h, h/5, 256, 420, gap, n, low, high, offset, speed


def compile_solver():
    lib = HERE/"independent.so"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-ffp-contract=off",
                    "-shared", "-fPIC", str(HERE/"independent.cpp"), "-o", str(lib)], check=True)
    fun = C.CDLL(str(lib)).escape
    i, d, p = C.c_int, C.c_double, C.c_void_p
    fun.argtypes = [i, i, i, d, d, d, d, p, p, p]
    fun.restype = None
    return fun


def trial(solver, key):
    h, dt, width, duration, gap, target, low, high, fraction, speed = key
    assert all(abs(round(x/h)*h-x) < 1e-12 for x in (4, 5, 6, 12, width))
    assert all(abs(round(t/dt)*dt-t) < 1e-12 for t in (240, duration))
    out = np.zeros(len(FIELDS.split()))
    solver(round(width/h), round(240/dt), round(duration/dt), h, dt, gap, speed,
           STAGES.ctypes.data, STENCIL.ctypes.data, out.ctypes.data)
    assert np.isfinite(out).all()
    print(h, gap, target, fraction, "observed", int(out[3]), "crossings",
          round(out[8], 2), round(out[9], 2), "later", round(out[12], 2), flush=True)
    return (*key, *out)


def main():
    edges = predictions(HERE/"bands.csv")
    solver = compile_solver()
    with (HERE/"results.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow((KEY+" "+FIELDS).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for row in pool.map(lambda key: trial(solver, key), cases(edges)):
                writer.writerow(row)
                file.flush()


if __name__ == "__main__":
    main()
