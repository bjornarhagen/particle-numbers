"""Numerical kernel interface, smooth random kicks and analytic length check."""
import ctypes as C
import csv
from functools import lru_cache
import os
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
FIELDS = "time length turns min_amplitude max_phase_step pressure kinetic energy".split()


def build():
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                    "-ffp-contract=off", "-shared", "-fPIC", str(HERE / "twist.cpp"),
                    "-o", str(HERE / "twist.so")], check=True)


@lru_cache(None)
def solver():
    fun = C.CDLL(str(HERE / "twist.so")).evolution
    i, d, p = C.c_int, C.c_double, C.c_void_p
    fun.argtypes = [i, d, d, d, i, i, p, p, p, p, i, d]
    fun.restype = i
    return fun


def lengths():
    with open(HERE / "lengths.csv") as f:
        return [(int(r["id"]), float(r["length"])) for r in csv.DictReader(f)]


def equilibrium(turns, tension, n=None):
    if not 0 < tension < 1/12 or not turns:
        return None
    wave = 2*np.pi*abs(turns) if n is None else 2*n*np.sin(np.pi*abs(turns)/n)
    return wave / np.sqrt((1-np.sqrt(1-12*tension))/3)


def initial(idx, length, factor=1, rms=1.0):
    # Deterministic periodic interpolation of scalar kicks at unit-scale knots.
    n = max(64, int(np.ceil(length / 4)) * 16) * factor
    k = max(6, round(length))
    rng = np.random.Generator(np.random.PCG64(8675309 + idx))
    values = rng.normal(size=k)
    values -= values.mean()
    # Exact mean square of smoothstep interpolation. Independent of the mesh.
    values /= np.sqrt(np.mean((26*values**2 + 9*values*np.roll(values,-1))/35))
    q = (np.arange(n)+.5)*k/n
    j = q.astype(int)
    s = q-j
    s = (3-2*s)*s*s
    u = np.zeros((2,n))
    u[0] = 1
    v = np.zeros_like(u)
    v[1] = rms*(values[j]*(1-s) + values[(j+1)%k]*s)
    return u,v


def evolve(length, tension, u, v=None, duration=400, sample=1., refine=1, penalty=0.):
    u = np.ascontiguousarray(u, dtype=np.float64)
    v = np.zeros_like(u) if v is None else np.ascontiguousarray(v, dtype=np.float64)
    n = u.shape[1]
    if (u.shape not in [(2,n),(3,n)] or v.shape != u.shape or n < 4 or length <= 2
            or sample <= 0 or duration <= 0 or refine < 1):
        raise ValueError("Invalid restart or integration parameters")
    # Courant limit based on the cutoff length. Use a divisor of the sample time.
    limit = min(.05/refine, .60*np.sqrt(2*length)/n)
    stride = int(np.ceil(sample/limit))
    dt = sample/stride
    steps = round(duration/sample)*stride
    out = np.empty((steps//stride+2, len(FIELDS)))
    final = np.empty_like(u)
    count = solver()(n, length, tension, dt, steps, stride, u.ctypes.data,
                     v.ctypes.data, out.ctypes.data, final.ctypes.data, len(u), penalty)
    if count < 1 or not np.isfinite(out[:count]).all():
        raise FloatingPointError("Integration failed")
    return out[:count],final
