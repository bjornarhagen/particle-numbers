"""Check the breathing sidebands, extraction method and exterior reflections."""
import cmath
import csv
from math import asin, asinh, ceil, exp, isclose, isfinite, pi, sin, sqrt
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/name) for name in
                ("16-profiles", "17-radial", "20-fold", "37-spectrum")]
import profiles as p
import radiation
import spectrum


BASE, WIDE, FINE = (.25, 640, .1), (.25, 896, .1), (.125, 640, .05)
FIRST = {.988: 2, .9895: 3, .98985: 4}
SENSORS = np.arange(160, 321, 2)


def read(name):
    rows = {}
    with (HERE/name).open() as file:
        for raw in csv.DictReader(file):
            data = {k: float(v) if v else None for k, v in raw.items()}
            assert all(isfinite(v) for v in data.values() if v is not None)
            row = SimpleNamespace(**data)
            key = row.h, row.width, row.dt, row.w, row.kick
            if "n" in data:
                key = (*key, row.n)
            assert key not in rows
            rows[key] = row
    return rows


def synthetic(h, dt, n):
    """Inject known outgoing and incoming waves with a carrier above Nyquist."""
    assert np.array_equal(SENSORS, radiation.SENSORS)
    t = np.arange(10000, 50001, 5)
    tau = t-t.mean()
    sigma = 2*pi*32/(t[-1]-t[0])
    edge = 2*asin(dt/2)/dt
    carrier = edge-(n-.45)*sigma
    center = (.15+.0004*np.cos(sigma*tau+.7))*np.exp(1j*carrier*tau)
    frequency = carrier+n*sigma
    k = 2*asin(h/2*sqrt((2*sin(frequency*dt/2)/dt)**2-1))/h
    phase = np.exp(1j*k*SENSORS)
    wave = np.exp(1j*frequency*tau[:, None])*(2e-9*phase.conj()+3e-10j*phase)
    _, rate, amp, threshold, lines = radiation.observe(t, center, wave, h, dt, .998*sigma, carrier)
    assert abs(rate-sigma) < 1e-9 and abs(amp-.0004) < 1e-12 and threshold == edge
    assert lines[n-2][3] is None
    outward, inward, residual, lower, higher = lines[n-1][8:]
    assert isclose(outward, 2e-9, rel_tol=1e-6) and isclose(inward, 3e-10, rel_tol=1e-6)
    assert residual < 3e-6 and max(lower, higher) < 1e-15


def reflection(row):
    """Steady incoming/outgoing ratio for the linear damped exterior of 39."""
    h, dt, width, f = row.h, row.dt, row.width, row.frequency
    mass = 1-(2*sin(f*dt/2)/dt)**2
    velocity = sin(f*dt)/dt
    # z = Y[j+1]/Y[j] for the solution with a fixed zero at the outer wall.
    z = 0.
    for j in range(round(width/h)-1, round(352/h), -1):
        gamma = .6*((j*h-352)/(width-352))**4
        z = 1/(2+h*h*(mass+1j*gamma*velocity)-z)
    step = cmath.exp(1j*row.k*h)
    return abs((z-step.conjugate())/(step-z))


def steady(row):
    """Rebuild the profile and bracket the vibration frequency from 37."""
    h, dt, w = row.h, row.dt, row.w
    r, u, v, _ = p.at_frequency(w, h, row.width)
    q = 4*pi*h*w*sqrt(1-(w*dt/2)**2)*np.sum((r*v)**2)
    assert abs(q-row.q) < 1e-8
    matrix, gap = spectrum.operators(r[1:-1], (u[1:-1], v[1:-1]), w, dt)
    assert isclose(gap, row.gap)
    assert spectrum.negatives(*matrix(row.predicted-1e-8)) == 1
    assert spectrum.negatives(*matrix(row.predicted+1e-8)) == 2


def line(row, trial):
    h, dt, f = row.h, row.dt, row.frequency
    assert isclose(f, trial.carrier+row.n*trial.breathing)
    assert abs(row.distance-(f-trial.threshold)) < 1e-12
    assert all(x >= 0 for x in (row.near, row.outer, row.lower, row.higher, row.center))
    assert row.far > 0 and 20*(row.near**2+row.outer**2) <= len(SENSORS)*row.far**2
    square = (2*sin(f*dt/2)/dt)**2-1
    if row.n < FIRST[row.w]:
        assert square < 0 and row.distance < 0
        assert row.k is row.outward is row.inward is row.residual is None
        assert row.outer < .07*row.near
        if row.w == .988:
            decay = 2*asinh(.5*h*sqrt(-square))/h
            assert isclose(row.outer/row.near, exp(-122*decay), rel_tol=.004)
        return
    assert row.distance > 0 and 0 < row.k < pi/h
    assert abs(square-(2*sin(.5*row.k*h)/h)**2) < 1e-12
    assert 0 <= row.residual <= 1 and min(row.outward, row.inward) >= 0
    # Least-squares residuals are orthogonal to both waves. Their unknown
    # relative phase can affect fitted power only through the overlap below.
    a, b = row.outward/row.far, row.inward/row.far
    overlap = abs(np.mean(np.exp(2j*row.k*SENSORS)))
    assert abs(1-row.residual**2-a*a-b*b) <= 2*a*b*overlap+1e-10
    for band in (row.near, row.outer):
        assert abs(band/row.far-a) <= b+sqrt(len(SENSORS)/20)*row.residual+1e-10


def comparisons(trials, lines):
    for i, grid in enumerate((BASE, WIDE, FINE)):
        for w in FIRST:
            a, b = [trials[*grid, w, kick].amplitude for kick in (.0016, .0008)]
            assert 1.999 < a/b < 2.006

        def ratio(w, n):
            high, low = [lines[*grid, w, kick, n] for kick in (.0016, .0008)]
            return high.outward/low.outward

        for n, tolerance in ((2, .002), (3, .003), (4, .2)):
            assert abs(ratio(.988, n)-2**n) < tolerance
        assert 16 < ratio(.9895, 4) < 16.7
        third = lines[*grid, .9895, .0016, 3]
        fourth = lines[*grid, .9895, .0016, 4]
        assert abs(ratio(.9895, 3)-(2.865, 18.895, .848)[i]) < .05
        assert third.residual > .09 and fourth.residual < .0011
        assert third.inward/third.outward > 9*reflection(third)
        assert 2.30 < ratio(.98985, 4) < 2.44
        assert lines[*grid, .98985, .0016, 4].residual > .18

    for key, r in trials.items():
        if r.w != .988:
            continue
        second = lines[*key, 2]
        assert 2.087 < second.outward/r.amplitude**2 < 2.099
        assert second.residual < .00013 and second.lower > second.far > second.higher
        assert isclose(second.inward/second.outward, reflection(second), rel_tol=.008)
        third = lines[*key, 3]
        assert 10.25 < third.outward/r.amplitude**3 < 10.32


def check():
    synthetic(.25, .1, 2)
    synthetic(.125, .05, 4)
    trials, lines = read("trials.csv"), read("lines.csv")
    expected = {(*g, w, kick) for g in (BASE, WIDE, FINE) for w in FIRST
                for kick in ((.0004, .0008, .0016, .0032) if g == BASE else (.0008, .0016))}
    assert trials.keys() == expected and lines.keys() == {(*k, n) for k in expected for n in range(1, 7)}
    for key, r in trials.items():
        reference = trials[*key[:-1], .0016]
        if r.kick == .0016:
            steady(r)
        assert (r.q, r.gap, r.predicted) == (reference.q, reference.gap, reference.predicted)
        assert 0 <= r.error < 1e-8 and .11 < r.amplitude/r.kick < .38
        assert isclose(r.threshold, 2*asin(r.dt/2)/r.dt)
        assert 0 < r.carrier-(r.threshold-r.gap) < .000018
        assert .97 < r.breathing/r.predicted < 1
        assert ceil(r.gap/r.predicted) == FIRST[r.w] == ceil((r.threshold-r.carrier)/r.breathing)
        for n in range(1, 7):
            line(lines[*key, n], r)
    comparisons(trials, lines)
    print("39   Verified 24 pulses, 144 sidebands, synthetic waves and the damping layer")


if __name__ == "__main__":
    check()
