"""Check the radial recurrence, vacuum matching and both threshold tables."""
import csv
from math import asin, isclose, isfinite, log2, pi, sin, sinh
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/name) for name in ("16-profiles", "17-radial", "20-fold")]
import fold
import profiles as p
import spectrum


ORDERS = (1, 2, 3, 4, 5, 8, 12, 16)
CASES = [(1, n) for n in ORDERS]+[(0, 1)]


def dense(data):
    a, b, c, d, k = data
    n = len(a)
    mat = -np.eye(3*n, k=3)-np.eye(3*n, k=-3)
    for i in range(n):
        j = 3*i
        mat[j:j+3, j:j+3] = [[a[i], b[i], 0], [b[i], c[i], k[i]], [0, k[i], d[i]]]
    return mat


def check_matrix():
    rng = np.random.default_rng(37)
    for size in (3, 8, 19):
        for _ in range(25):
            data = rng.normal(size=(5, size))
            expected = np.count_nonzero(np.linalg.eigvalsh(dense(data)) < 0)
            assert spectrum.negatives(*data) == expected

    # Differentiate the laboratory-frame recurrence at two vibration phases.
    h, dt, w, rate = .25, .1, .976, .023
    r = h*np.arange(1, 9)
    u, v = rng.uniform(.2, .9, (2, len(r)))
    x, y, z = rng.normal(size=(3, len(r)))
    theta = 2*asin(w*dt/2)

    def residual(eps, phase):
        def layer(j):
            t = phase+j*rate*dt
            a = r*(u-1)+eps*x*np.cos(t)
            b = r*v+eps*(y*np.cos(t)+1j*z*np.sin(t))
            return np.array([a, b*np.exp(1j*theta*j)])

        now = layer(0)
        a, b = now
        real, power = 1+a/r, abs(b/r)**2
        force = np.array([r*real*(1-real**2-4.5*power),
                          b*(4.5*(1-real**2)-1-16*power)])
        accel = (layer(-1)+layer(1)-2*now)/dt**2
        return h*h*(accel-force)-np.diff(np.pad(now, ((0, 0), (1, 1))), n=2, axis=1)

    def diff(phase, eps=1e-5):
        return (residual(eps, phase)-residual(-eps, phase))/(2*eps)

    rx, ry = diff(0).real
    rz = diff(pi/2)[1].imag
    matrix, _ = spectrum.operators(r, (u, v), w, dt, False)
    result = dense(matrix(rate))@np.column_stack((x, y, z)).ravel()
    np.testing.assert_allclose(result, np.column_stack((rx, ry, rz)).ravel(),
                               atol=1e-7, rtol=0)

    # Eliminate a long chain of actual vacuum sites from the outer end.
    r = np.arange(1., 3.)
    f = (np.ones_like(r), np.zeros_like(r))
    wall, gap = spectrum.operators(r, f, w, dt, False)
    matched, _ = spectrum.operators(r, f, w, dt)
    for rate in (0., .009, .018):
        block = dense(wall(rate))[-3:, -3:]
        tail = np.zeros_like(block)
        for _ in range(160):
            tail = np.linalg.inv(block-tail)
        np.testing.assert_allclose(dense(matched(rate))[-3:, -3:], block-tail,
                                   atol=1e-12, rtol=0)
    # At the upper sideband threshold, the limiting continuation is constant.
    upper = np.array([0., 1., 1.])
    correction = (dense(wall(gap))-dense(matched(gap)))[-3:, -3:]
    np.testing.assert_allclose(correction@upper, upper, atol=5e-8, rtol=0)


def read(name, keys):
    records = {}
    with (HERE/name).open() as file:
        for raw in csv.DictReader(file):
            r = {k: float(v) for k, v in raw.items() if v}
            assert all(isfinite(x) for x in r.values())
            key = tuple(r[k] for k in ("h width dt "+keys).split())
            assert key not in records
            records[key] = r
    return records


def check_state(r, f, w, dt, q, gap):
    theta = 2*asin(w*dt/2)
    assert abs(4*pi*r[0]*sin(theta)/dt*np.sum((r*f[1])**2)-q) < 1e-7
    assert abs(2*sin((theta+gap*dt)/2)/dt-1) < 1e-13


def check_grid(grid, modes, edges):
    h, width, dt = grid
    r = p.interior(h, width)
    w = p.START
    start = f = p.solve(r, w)
    edge = edges[*grid, 1, 1]
    for t in spectrum.FREQUENCIES:
        row = modes[*grid, t]
        while w > t+.0021:
            w -= .002
            f = p.solve(r, w, f)
        f, w = p.solve(r, t, f), t
        check_state(r, f, w, dt, row["q"], row["gap"])
        matrix, gap = spectrum.operators(r, f, w, dt)
        assert spectrum.negatives(*matrix(.005*gap)) == 1
        assert spectrum.negatives(*matrix(gap)) == row["count"]
        if t < edge["w"]:
            assert row["count"] == 1 and "frequency" not in row and "length" not in row
            continue
        rate, length = row["frequency"], row["length"]
        assert row["count"] == 2 and 0 < rate < gap and length > 0
        eps = min(5e-9, (gap-rate)/4)
        assert [spectrum.negatives(*matrix(rate+s*eps)) for s in (-1, 1)] == [1, 2]
        side = 2*sin(asin(w*dt/2)+rate*dt/2)/dt
        assert abs(side**2+(2*sinh(h/(2*length))/h)**2-1) < 1e-12

    w = edge["w_fold"]
    f = p.solve(r, w, start)
    check_state(r, f, w, dt, edge["q_fold"], edge["gap_fold"])
    assert abs(fold.slope(r, f, w, dt)) < 1e-5
    left, right = [fold.slope(r, p.solve(r, t, f), t, dt) for t in (w-1e-6, w+1e-6)]
    rate = fold.constants(r, f, w, dt, (right-left)/2e-6)[3]
    assert isclose(rate, edge["rate"], rel_tol=1e-6)
    seed = p.solve(r, .982, start)
    for exterior, n in CASES:
        row = edges[*grid, exterior, n]
        assert all(row[k] == edge[k] for k in ("w_fold", "q_fold", "gap_fold", "rate"))
        assert isclose(row["excess"], row["q"]-row["q_fold"])
        assert isclose(row["predicted"], (row["gap_fold"]/(n*row["rate"]))**4)
        t = row["w"]
        assert .974 < t < w
        shape = p.solve(r, t, seed if t < .98 else start)
        check_state(r, shape, t, dt, row["q"], row["gap"])
        for shift, expected in ((-2e-8, 1), (2e-8, 2)):
            x = t+shift
            matrix, gap = spectrum.operators(r, p.solve(r, x, shape), x, dt, exterior)
            assert spectrum.negatives(*matrix(gap/n)) == expected

    series = [edges[*grid, 1, n] for n in ORDERS]
    ratios = [a["excess"]/a["predicted"] for a in series]
    assert all(x > y > 1 for x, y in zip(ratios, ratios[1:]))
    assert 6.6 < ratios[0] < 6.7 and ratios[-1] < 1.003
    slope = log2(edges[*grid, 1, 16]["excess"]/edges[*grid, 1, 8]["excess"])
    assert -4.012 < slope < -4.010


def check():
    check_matrix()
    modes, edges = read("modes.csv", "w"), read("edges.csv", "exterior n")
    grids = spectrum.GRIDS
    assert modes.keys() == {(*g, w) for g in grids for w in spectrum.FREQUENCIES}
    assert edges.keys() == {(*g, exterior, n) for g in grids for exterior, n in CASES}
    assert len(modes) == 112 and len(edges) == 63
    for grid in grids:
        check_grid(grid, modes, edges)
    for h, dt in ((.25, .1), (.0625, .025)):
        for exterior in (0, 1):
            a, b = [edges[h, width, dt, exterior, 1]["q"] for width in (128, 256)]
            if exterior:
                assert abs(a-b) < 1e-5
            else:
                assert .6 < b-a < .8
    print("37   Verified the three radial channels, vacuum tails and 63 threshold crossings")


if __name__ == "__main__":
    check()
