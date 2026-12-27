"""Check the positive Fourier coefficients against the nonlinear radial equations."""
import csv
from math import asin, isclose, isfinite, pi, sin
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/name) for name in
                ("16-profiles", "17-radial", "20-fold", "37-spectrum")]
import emission
import profiles as p


def read(name):
    with (HERE/name).open() as file:
        for raw in csv.DictReader(file):
            row = {k: float(v) for k, v in raw.items()}
            assert all(isfinite(x) for x in row.values())
            yield row


def check_polynomial(r, dt, theta, sigma, terms):
    # At order j the +j harmonic only involves positive harmonics and the
    # background. Use a formal complex variable for these coefficients.
    # The two series for v and its conjugate are independent at positive order.
    h = r[0]
    n = len(terms)-1
    u, a, z = np.moveaxis(terms, 1, 0)
    coeff = np.stack((u, a+z, a-z), axis=1)
    # Keep the highest term visible, even when its unscaled coefficient is huge.
    scale = (.04/np.max(abs(coeff[-1])))**(1/n)
    angles = 2*pi*np.arange(4*n+1)/(4*n+1)  # The cubic terms have degree at most 3n.

    def layer(j):
        phases = scale*np.exp(1j*(angles+j*sigma*dt))
        powers = phases[:, None]**np.arange(n+1)
        fields = np.einsum("ij,jkr->kir", powers, coeff)
        return fields*np.exp(1j*j*theta*np.array([0, 1, -1]))[:, None, None]

    now = layer(0)
    u, v, b = now
    power = v*b
    d = 1-u*u
    g = 4.5*d-1-16*power
    force = np.array([u*(d-4.5*power), v*g, b*g])
    accel = (layer(-1)+layer(1)-2*now)/dt**2
    # Include the origin and omit the last site, where the tail is matched.
    radial = r*(now-np.array([1, 0, 0])[:, None, None])
    lap = np.diff(np.pad(radial, ((0, 0), (0, 0), (1, 0))), n=2, axis=-1)/h**2
    residual = (r*(accel-force))[..., :-1]-lap
    errors = abs(np.fft.fft(residual, axis=1))/len(angles)
    assert np.max(errors[:, 1]) < 1e-6  # The inverse iteration uses a shifted frequency.
    assert np.max(errors[:, 2:n+1]) < 1e-9


def small_box(h, dt, w):
    """Recompute with a much shorter radius and retain intermediate harmonics."""
    r, u, v, _ = p.at_frequency(w, h, 128)
    f = np.array([u, v])[:, 1:-1]
    r = r[1:-1]
    solve = emission.solve
    solutions = []

    def record(matrix, rhs):
        result = solve(matrix, rhs)
        solutions.append(result)
        return result

    with patch.object(emission, "solve", record):
        n, gap, sigma, k, mode, outgoing = emission.harmonics(r, f, w, dt)
    assert isclose(2*p.center(mode)[1], 1)
    theta = 2*asin(w*dt/2)
    assert (n-1)*sigma < gap < n*sigma and 0 < k*h < pi
    assert isclose(2*sin((theta+gap*dt)/2)/dt, 1)
    assert isclose((2*sin((theta+n*sigma*dt)/2)/dt)**2, 1+(2*sin(k*h/2)/h)**2)
    terms = [np.vstack((f, np.zeros_like(r))), mode]
    terms.extend(result/r for result in solutions[-(n-1):])
    check_polynomial(r, dt, theta, sigma, terms)
    # Determine direction, complex phase and normalization over many sites.
    use = r >= 96
    tail = r[use]*(terms[-1][1, use]+terms[-1][2, use])
    assert np.max(abs(tail*np.exp(1j*k*r[use])/outgoing-1)) < 1e-7
    return n, gap, sigma, k, outgoing


def synthetic(row):
    """A known outgoing wave plus a ten-percent reflection at nonzero phases."""
    h, dt, w, n = (row[x] for x in ("h", "dt", "w", "n"))
    sigma, k = row["sigma"], row["k"]
    coef = complex(row["real"], row["imag"])
    amplitude = .0002
    t = np.arange(10000, 80001, 5) if n == 2 else np.arange(80000, 240001, 5)
    phase = sigma*t+1.1
    rotation = np.exp(1j*(2*asin(w*dt/2)*t/dt+.67))
    center = rotation*(.24+amplitude*np.cos(phase))
    wave = np.exp(-1j*k*emission.SENSORS)
    field = np.outer(amplitude**n*rotation*np.exp(1j*n*phase), coef*(wave+.1j*wave.conj()))
    fit = emission.extract(t, center, field, h, dt, w, sigma, int(n))
    assert isclose(fit[4], amplitude, rel_tol=1e-7)
    assert abs(complex(*fit[6:8])/coef-1) < 1e-6
    assert abs(fit[8]/abs(coef)-.1) < 1e-6 and fit[9] < 1e-6


def check_theory():
    predictions = {}
    cache = {}
    for name, frequencies, first, grids in (
        ("predictions.csv", (.988, .9895, .98985), 2, ("main", "wide", "fine")),
        ("higher.csv", (.98995, .99001, .99005, .990074), 5, ("wide", "fine")),
    ):
        expected = {(*emission.GRIDS[g], w) for g in grids for w in frequencies}
        for row in read(name):
            key = tuple(row[x] for x in emission.KEY.split())
            expected.remove(key)
            predictions[key] = row
            h, _, dt, w = key
            if (h, dt, w) not in cache:
                cache[h, dt, w] = small_box(h, dt, w)
            n, gap, sigma, k, outgoing = cache[h, dt, w]
            assert row["n"] == n == first+frequencies.index(w)
            assert isclose(row["gap"], gap)
            assert isclose(row["sigma"], sigma, rel_tol=1e-7)
            assert isclose(row["k"], k, rel_tol=1e-6)
            assert abs(complex(row["real"], row["imag"])/outgoing-1) < 1e-6
            if n in (2, 8) and key[:3] == emission.GRIDS["fine"]:
                synthetic(row)
        assert not expected
    return predictions


def reflection(row, frequency):
    """Solve the steady linear exterior toward the last undamped site."""
    h, dt, width = (row[x] for x in ("h", "dt", "width"))
    mass = 1-(2*sin(frequency*dt/2)/dt)**2
    velocity = sin(frequency*dt)/dt
    ratio = 0j
    for j in range(round(width/h)-1, round(352/h), -1):
        gamma = .6*((j*h-352)/(width-352))**6
        ratio = 1/(2+h*h*(mass+1j*gamma*velocity)-ratio)
    step = np.exp(1j*row["k"]*h)
    return abs((ratio-step.conjugate())/(step-ratio))


def check_launch(r, grid, w):
    h, width, dt = grid
    radius, _, v, _ = p.at_frequency(w, h, width)
    omega = sin(2*asin(w*dt/2))/dt
    q = 4*pi*h*omega*np.sum((radius*v)**2)
    assert abs(r["q"]-q) < 1e-9
    assert abs(q-r["corrected"]) < 1e-9
    assert abs(q-r["before"]) < .02
    assert 0 <= r["error"] < 1e-9
    assert .23 < r["center_min"] < r["center_max"] < .26


def check_line(r, prediction, file):
    n = prediction["n"]
    h, dt = r["h"], r["dt"]
    gap = 2*asin(dt/2)/dt-r["carrier"]
    assert (n-1)*r["sigma"] < gap < n*r["sigma"]
    f = r["carrier"]+n*r["sigma"]
    assert abs((2*sin(f*dt/2)/dt)**2-1-(2*sin(h*r["k"]/2)/h)**2) < 1e-12
    assert 0 < r["k"]*h < pi
    assert .9 < r["size"]/r["amplitude"] < 1.12
    assert .97 <= r["sigma"]/prediction["sigma"] < 1
    assert 0 <= r["residual"] <= 1 and r["inward"] >= 0
    assert min(r[k] for k in ("inner_size", "outer_size", "lower", "higher")) > 0
    observed = complex(r["real"], r["imag"])
    coefficient = complex(prediction["real"], prediction["imag"])
    error = abs(observed/coefficient-1)
    if (r["start"], r["stop"]) != ((30000, 80000) if file == "signals" else (80000, 240000)):
        return

    reflected = r["inward"]/abs(observed)
    discrepancy = abs(reflection(r, f)-reflected)
    if n in (2, 3):
        assert error < (.00032 if n == 2 else .0044)
        assert r["residual"] < 3e-6 and discrepancy < 5e-8
    elif file == "signals":
        assert error > .06 and r["residual"] > .02 and discrepancy > .02
    elif n in (4, 5, 6):
        assert error < {4: .041, 5: .038, 6: .101}[n]
        assert r["residual"] < {4: 5e-5, 5: 8e-5, 6: .0022}[n]
        assert discrepancy < (4e-6 if n < 6 else 4e-5)
        if n == 4 and r["amplitude"] == .0002 and h == .25:
            assert abs(abs(observed/coefficient)-1) < .005
            assert abs(reflected-(.01407 if r["width"] == 896 else .0007)) < .00002
    elif n == 7:
        assert .16 < error < .49
    elif h == .25:
        assert error > 3000 and r["residual"] > .13
        if r["amplitude"] == .0003 and r["quadrant"] == 0:
            assert isclose(r["sigma"]/prediction["sigma"], .97, abs_tol=1e-8)
    else:
        assert .47 < error < .69


def check_runs(predictions, file, launches):
    expected = set()
    for key, row in predictions.items():
        h, width, dt, w = key
        if file == "signals" and row["n"] <= 4:
            many = (h, width, dt) == (.25, 896, .1)
            scales = (.0002, .0004) if many else (.0002,)
            phases = (0, 1, 2, 3) if many else (0, 2)
        elif file == "late" and row["n"] == 4:
            scales, phases = (.0001, .0002, .0004), (0, 2)
        elif file == "measured" and row["n"] > 4:
            scales, phases = ((.0003, .0002) if h == .25 else (.0003,)), (0, 2)
        else:
            continue
        expected.update((*key, a, phase) for a in scales for phase in phases)
    if file == "signals":
        windows = ((10000, 50000), (30000, 80000), (10000, 80000))
    else:
        windows = ((80000, 160000), (160000, 240000), (80000, 240000))
    samples = {(*k, a, b) for k in expected for a, b in windows}
    count = len(expected)
    for r in read(launches+".csv"):
        key = tuple(r[k] for k in emission.RUN.split())
        expected.remove(key)
        check_launch(r, key[:3], key[3])
    for r in read(file+".csv"):
        key = tuple(r[k] for k in emission.RUN.split())
        samples.remove((*key, r["start"], r["stop"]))
        check_line(r, predictions[key[:4]], file)
    assert not expected and not samples
    return count


def check():
    predictions = check_theory()
    trials = sum(check_runs(predictions, *pair) for pair in (
        ("signals", "launches"), ("late", "extended"), ("measured", "starts")))
    print(f"40   Verified {len(predictions)} complex predictions, {trials} launches and exterior reflections")


if __name__ == "__main__":
    check()
