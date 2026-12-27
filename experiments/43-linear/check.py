"""Verify the rate equation, one-step map, branch signs and grid comparisons."""
import csv
from math import cos, cosh, isclose, isfinite, pi, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/name) for name in ("16-profiles", "23-cube")]
import linear_clock as clock


def rows(path):
    with path.open() as f:
        for raw in csv.DictReader(f):
            r = {k: float(v) for k, v in raw.items() if k != "branch" and v}
            assert all(isfinite(v) for v in r.values())
            yield (r["h"], r["width"], r["dt"]), r


def dense():
    """Use a tiny cube and invert the whole phase matrix without projection."""
    cube = clock.Cube((2., 6., .4))
    # Choose a positive exact phase vector by solving L v = 0 for u² pointwise.
    w = .99
    v = np.full((3, 3, 3), .01)
    u = np.sqrt(1+(cube.lap(v)/v-1+w*w-16*v*v)/clock.G)
    h, width, d = cube.grid
    eye = np.eye(v.size)
    lap = cube.lap(eye.reshape(-1, 3, 3, 3)).reshape(eye.shape).T
    U, V = u.ravel(), v.ravel()
    g = clock.G
    a = -lap+np.diag(3*U**2+g*V**2-1)
    b = np.diag(2*g*U*V)
    phase = -lap+np.diag(1-w*w+g*(U**2-1)+16*V**2)
    assert np.max(abs(phase@V)) < 1e-14
    c = 1-(w*d)**2/2
    rhs = np.concatenate((0*V, V))
    for x in (-.001, .001):
        coefficient = 4*w*w*(1-(w*d/2)**2)*x*(1+d*d*x/4)
        shift = phase+c*x*eye
        second = shift+np.diag(32*V**2)+coefficient*np.linalg.inv(shift)
        free = np.linalg.solve(np.block([[a+x*eye, b], [b, second]]), rhs)
        value, residual, (X, Y, Z) = clock.secular(cube, (u, v), w, x)
        # Restoring the omitted projection rescales the inhomogeneous solution.
        assert residual < 1e-9
        np.testing.assert_allclose(np.stack((X, Y)).ravel()/value, free, rtol=1e-8, atol=1e-10)
        expected = -np.sign(x)*sqrt(abs(coefficient))*np.linalg.solve(shift, Y.ravel())
        np.testing.assert_allclose(Z.ravel(), expected, rtol=1e-8, atol=1e-10)


def check():
    dense()
    base = clock.GRIDS[0]
    folds = {k: r for k, r in rows(HERE.parent/"23-cube"/"profiles.csv") if r["delta"] == 0}
    timed = {(k, r["delta"]): r for k, r in rows(HERE.parent/"31-clocks"/"times.csv")
             if r["epsilon"] == .0004}
    expected = {(grid, 4.**-j) for grid in clock.GRIDS
                for j in (range(4, 13) if grid == base else (6, 8, 10, 12))}
    modes = {}
    for grid, row in rows(HERE/"modes.csv"):
        d = grid[2]
        sign, delta, rate = row["direction"], row["delta"], row["rate"]
        key = grid, delta, sign
        assert sign in (-1, 1) and key not in modes and rate > 0
        assert (row["w"]-folds[grid]["w"])*sign > 0
        assert abs(row["mismatch"]) < 3e-13 and row["residual"] < 2e-15
        assert abs(row["secular"]) < 1e-10 and 1 <= row["iterations"] <= 5
        assert max(row["linear_error"], row["step_error"]) < 3e-10
        even = cosh if sign > 0 else cos
        assert abs(even(rate*d)-1-.5*row["eigenvalue"]*d*d) < 5e-16
        modes[key] = row
    assert modes.keys() == {(*k, s) for k in expected for s in (-1, 1)}
    for grid, r in rows(HERE/"pairs.csv"):
        delta = r["delta"]
        expected.remove((grid, delta))
        a, b = [modes[grid, delta, s]["rate"] for s in (-1, 1)]
        assert r["frequency"] == a and r["growth"] == b
        assert isclose(r["predicted"], folds[grid]["rate"]*delta**.25)
        assert b < r["predicted"] < a
        assert isclose(r["ratio"], 2*pi*b/a)
        assert isclose(r["correction"], (1-b/a)/sqrt(delta))
        assert .368 < r["correction"] < .379
        if delta == 4**-12:
            assert 6.28260 < r["ratio"] < 6.28262
        key = grid, float(f"{delta:.16g}")
        if key in timed and 4**-10 <= delta <= 4**-8:
            assert abs(timed[key]["ratio"]-r["ratio"]) < .002
        if grid == base and delta < 4**-10:
            assert abs(timed[key]["ratio"]-r["ratio"]) > 2*pi-r["ratio"]
    assert not expected

    # Reconstruct the closest two eigenmodes without using their saved frequencies.
    cube = clock.Cube(base)
    for s in (-1, 1):
        row = modes[base, 4**-12, s]
        w = row["w"]
        state = clock.refine(cube, w, None)
        # At zero rate the omitted projection restores precisely the
        # derivative of the stationary charge, in dimensionless form.
        v = state[1]
        dv = cube.tangent(state, w)[1]
        scale = sqrt(1-(w*cube.dt/2)**2)
        omega, derivative = w*scale, (1-(w*cube.dt)**2/2)/scale
        expected_zero = 1+2*omega*cube.dot(v, dv)/(derivative*cube.dot(v, v))
        assert abs(clock.secular(cube, state, w, 0.)[0]-expected_zero) < 1e-9
        x = row["eigenvalue"]
        left, right = [clock.secular(cube, state, w, x*factor)[0] for factor in (.9999, 1.0001)]
        assert left*right < 0
        value, residual, mode = clock.secular(cube, state, w, x)
        assert abs(value) < 1e-9 and residual < 1e-9
        assert clock.test_step(cube, state, w, mode, x) < 1e-8
    print("43   Verified 21 pairs of 3D modes, projection, branch signs and evolution stencil")


if __name__ == "__main__":
    check()
