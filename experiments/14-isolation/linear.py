"""Free-wave comparison for the isolated v fields, with reflecting walls."""
import ctypes as C
import os
from pathlib import Path
import subprocess

import numpy as np


def compile_linear():
    here = Path(__file__).resolve().parent
    lib = here/"linear.so"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-ffp-contract=off",
                    "-shared", "-fPIC", str(here/"linear.cpp"), "-o", str(lib)], check=True)
    step = C.CDLL(str(lib)).linear
    i, d, p = C.c_int, C.c_double, C.c_void_p
    step.argtypes = [i, d, d, d, i, p, p, d]
    step.restype = None
    return step


def controls(step):
    """Check both layers against NumPy and confirm that neither u array changes."""
    rng = np.random.default_rng(14)
    for n, h, dt, steps in ((1, .75, .25, 1), (5, .75, .25, 4), (6, .5, .2, 7)):
        cur, old = rng.normal(size=(2, 4, n, n, n))
        u, u_old = cur[:2].copy(), old[:2].copy()
        v, prev = cur[2:].copy(), old[2:].copy()
        for _ in range(steps):
            pad = np.pad(v, ((0, 0), (1, 1), (1, 1), (1, 1)), mode="edge")
            lap = np.diff(pad[:, :, 1:-1, 1:-1], 2, axis=1)
            lap += np.diff(pad[:, 1:-1, :, 1:-1], 2, axis=2)
            lap += np.diff(pad[:, 1:-1, 1:-1, :], 2, axis=3)
            v, prev = (2-dt**2)*v-prev+(dt/h)**2*lap, v
        step(n, h, dt, 0., steps, cur.ctypes.data, old.ctypes.data, 4.5)
        np.testing.assert_array_equal(cur[:2], u)
        np.testing.assert_array_equal(old[:2], u_old)
        now, last = (old, cur) if steps % 2 else (cur, old)
        np.testing.assert_allclose(now[2:], v, atol=1e-13, rtol=0)
        np.testing.assert_allclose(last[2:], prev, atol=1e-13, rtol=0)
