"""Measure 3D superlevel counts and the most prominent secondary peak."""
import ctypes as C
import os
from pathlib import Path
import subprocess

import numpy as np


def compile_bridge():
    here = Path(__file__).resolve().parent
    lib = here/"bridge.so"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-ffp-contract=off",
                    "-shared", "-fPIC", str(here/"bridge.cpp"), "-o", str(lib)], check=True)
    flood = C.CDLL(str(lib)).bridge
    flood.argtypes = [C.c_int, C.c_void_p, C.c_double, C.POINTER(C.c_double)]
    flood.restype = None

    def measure(power, h):
        """Return counts at 10/25/50/75%, peak, saddle, bridge, prominence and distance.

        Powers and prominence use units of the global maximum. Distance is
        between peak cells in model units. No secondary peak gives five zeros.
        """
        p = np.require(power, dtype=np.float64, requirements=["C", "A"])
        if p.ndim != 3 or p.shape != (len(p),)*3 or not 0 < p.size <= 2**31-1:
            raise ValueError("Expected a nonempty cubic grid with 32-bit cell indices")
        if not (0 <= p.min() and 0 < p.max() < np.inf and 0 < h < np.inf):
            raise ValueError("Expected finite nonnegative power, positive peak and spacing")
        out = (C.c_double*9)()
        flood(len(p), p.ctypes.data, h, out)
        return (*map(int, out[:4]), *out[4:])

    return measure


def controls(measure):
    # A flat top has no secondary peak, even with many equal neighbors.
    p = np.zeros((5, 5, 5))
    p[1:4, 1:4, 1:4] = 1
    assert measure(p, .75) == (1, 1, 1, 1, 0, 0, 0, 0, 0)

    # The 25% bridge joins both regions exactly at the cutoff. An off-axis
    # detour then raises the best connection to 50% with the same straight cut.
    p.fill(0)
    p[:, 2, 2] = [20, 10, 5, 10, 15]
    assert measure(p, .75) == (1, 1, 2, 2, .75, .25, .25, .50, 3)
    p[:, 1, 2] = 10
    assert measure(p, .75) == (1, 1, 1, 2, .75, .50, .50, .25, 3)

    # Neither a diagonal nor opposite walls join cells. Equal-height peaks
    # use the smallest flat index to break ties.
    p.fill(0)
    p[0, 0, 0] = p[1, 1, 0] = p[-1, 0, 0] = 1
    np.testing.assert_allclose(measure(p, 1), (3, 3, 3, 3, 1, 0, 0, 1, np.sqrt(2)))

    # The tallest shoulder has small prominence. The winning secondary peak
    # joins below the lowest counting threshold.
    p = np.zeros((7, 7, 7))
    p[3, 3, :] = [1, .82, .90, .84, .87, .05, .62]
    np.testing.assert_allclose(measure(p, .5), (2, 2, 2, 1, .62, .05, .05, .57, 3))
    p[3, 3, :] = [1, .09, .22, .18, .23, .02, .76]
    np.testing.assert_allclose(measure(p, .5), (3, 2, 2, 2, .76, .02, .02, .74, 3))
