"""Reconstruct each spatial fit from the complex readings and compare with 40."""
from collections import defaultdict
import csv
from math import acos, asin, isclose, isfinite, pi, sin
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent/"40-emission"
sys.path[:0] = [str(HERE.parent/name) for name in
                ("16-profiles", "17-radial", "20-fold", "37-spectrum", "40-emission")]
import wavelength


KEY = "h width dt w amplitude quadrant"
FRAME = KEY+" start stop taper"
RADII = np.arange(144, 337, 2)
WINDOWS = ((80000, 240000, 8), (80000, 240000, 16), (240000, 400000, 8),
           (400000, 560000, 8), (80000, 560000, 8), (80000, 560000, 16))
ORDERS = {.98995: 5, .99005: 7, .990074: 8}


def read(path, fields):
    with path.open() as file:
        for raw in csv.DictReader(file):
            row = {k: float(v) for k, v in raw.items()}
            assert all(isfinite(v) for v in row.values())
            yield tuple(row[k] for k in fields.split()), row


def number(row, prefix=""):
    return complex(row[prefix+"real"], row[prefix+"imag"])


def infer(y, lag):
    # The real cross term follows from the squared lengths of sum and difference.
    u = y[lag:-lag]
    v = (y[:-2*lag]+y[2*lag:])/2
    cosine = np.sum(abs(u+v)**2-abs(u-v)**2)/(4*np.sum(abs(u)**2))
    assert -1 < cosine < 1
    return cosine, acos(cosine)/(2*lag)


def reconstruct(row, readings):
    assert [r["radius"] for r in readings] == RADII.tolist()
    y = np.array([number(r) for r in readings])
    cosine, k = infer(y, 6)
    assert abs(cosine-row["cosine"]) < 1e-12
    assert isclose(k, row["measured_k"], rel_tol=1e-10)
    # On a symmetric interval the cosine and sine columns are orthogonal.
    # Fit the raw field, shift the phases to the origin, then normalize.
    mid = RADII.mean()
    a, b = np.cos(k*(RADII-mid)), np.sin(k*(RADII-mid))
    even, odd = (a@y)/(a@a), (b@y)/(b@b)
    phase = np.exp(1j*k*mid)
    norm = number(row, "norm_")
    out = (even+1j*odd)*phase/(2*norm)
    back = (even-1j*odd)/(2*phase*norm)
    error = np.linalg.norm(y-even*a-odd*b)/np.linalg.norm(y)
    assert abs(out/number(row, "outward_")-1) < 1e-9
    assert isclose(abs(back), row["inward"], rel_tol=1e-9)
    assert abs(error-row["residual"]) < 1e-10
    return k, infer(y, 1)[1], out, error


def check_signal(key, row, trial, readings, previous):
    h, width, dt, w, amplitude, quadrant, start, stop, taper = key
    n = trial["n"]
    carrier, rate = row["carrier"], row["rate"]
    assert 0 < carrier-2*asin(w*dt/2)/dt < 6e-6
    assert .96 < rate/trial["sigma"] < 1 and .9 < row["size"]/amplitude < 1.12
    assert isclose(abs(number(row, "norm_")), row["size"]**n, rel_tol=1e-10)
    frequency = carrier+n*rate
    distance = frequency-2*asin(dt/2)/dt
    assert 0 < distance < rate and n == row["order"]
    assert abs(frequency-row["frequency"]) < 1e-13
    assert abs(distance-row["distance"]) < 1e-13
    predicted = row["predicted_k"]
    assert 0 < predicted*h < pi
    assert abs((2*sin(frequency*dt/2)/dt)**2-1-(2*sin(predicted*h/2)/h)**2) < 1e-12

    if key[-3:] == (80000, 240000, 8):
        assert abs(carrier-previous["carrier"]) < 1e-10
        if (h, w, amplitude, quadrant) == (.25, .990074, .0003, 0):
            assert isclose(previous["sigma"]/trial["sigma"], .97, abs_tol=1e-7)
            assert .9623 < rate/trial["sigma"] < .9624
        else:
            assert isclose(rate, previous["sigma"], rel_tol=1e-7)
            assert isclose(row["size"], previous["size"], rel_tol=1e-7)

    k, short, out, residual = reconstruct(row, readings)
    discrepancy = abs(k/predicted-1)
    coefficient_error = abs(out/number(trial, "coefficient_")-1)
    if stop-start != 480000:
        return
    if n == 5:
        assert discrepancy < 2e-6 and residual < 1.1e-5 and coefficient_error < .038
    elif n == 7 and amplitude == .0003:
        assert discrepancy < .00017 and residual < .0021
        assert .215 < coefficient_error < .289 and abs(short/predicted-1) < .0024
    elif n == 7:
        assert .003 < discrepancy < .008 and .014 < residual < .025
    elif h == .125:
        assert discrepancy < .0064 and .40 < coefficient_error < .89
    elif amplitude == .0003:
        assert .037 < discrepancy < .26 and coefficient_error > 20
    else:
        assert residual > .10 and coefficient_error > .9


def synthetic():
    # Deliberately violate the dispersion law. Recovery must follow the field.
    h, dt, w, n = .25, .1, .990074, 8
    t = np.arange(80000, 240001, 10)
    k, rate, amplitude = .043, .001255, .0003
    carrier = 2*asin(w*dt/2)/dt+2e-6
    phase = rate*t+.93
    rotation = np.exp(1j*(carrier*t-.23))
    center = rotation*(.23+amplitude*np.cos(phase))
    out, back = 1e13*(.4+1.2j), 1e13*(.3-.5j)
    wave = np.exp(-1j*k*RADII)
    field = np.outer(rotation*amplitude**n*np.exp(1j*n*phase), out*wave+back*wave.conj())
    for taper in (8, 16):
        values, _ = wavelength.measure(t, center, field, h, dt, w, n, taper)
        row = dict(zip(wavelength.SIGNAL.split(), values, strict=True))
        assert isclose(row["rate"], rate, rel_tol=1e-7)
        assert isclose(row["measured_k"], k) and row["predicted_k"] < k/2
        assert abs(number(row, "outward_")/out-1) < 1e-7
        assert isclose(row["inward"], abs(back), rel_tol=1e-7) and row["residual"] < 1e-9
    # Same cosine at separation 12, but the intervening sites reject this fit.
    alias = np.exp(-1j*(2*pi/12-k)*RADII)
    result = wavelength.spatial(alias)
    assert isclose(result[1], k) and result[-1] > .99
    assert isclose(infer(alias, 1)[1], 2*pi/12-k)


def check():
    synthetic()
    expected = {(.25, 1280, .1, w, a, j) for w in ORDERS for j in (0, 2)
                for a in ((.0003,) if w == .98995 else (.0002, .0003))}
    expected.update((.125, 896, .05, .990074, .0003, j) for j in (0, 2))
    assert set(wavelength.cases()) == expected
    higher = dict(read(PREVIOUS/"higher.csv", "h width dt w"))
    starts = dict(read(PREVIOUS/"starts.csv", KEY))
    previous = {k: r for k, r in read(PREVIOUS/"measured.csv", KEY)
                if (r["start"], r["stop"]) == (80000, 240000)}
    trials = {}
    for k, row in read(HERE/"trials.csv", KEY):
        assert k not in trials
        trials[k] = row
        ref = higher[k[:4]]
        assert row["n"] == ORDERS[row["w"]] == ref["n"]
        assert isclose(row["sigma"], ref["sigma"]) and isclose(row["linear_k"], ref["k"])
        assert abs(number(row, "coefficient_")/number(ref)-1) < 1e-9
        for field in ("q", "before", "corrected"):
            assert abs(row[field]-starts[k][field]) < 1e-9
        assert abs(row["corrected"]-row["q"]) < 1e-9 and 0 <= row["error"] < 1e-9
    assert trials.keys() == expected
    sensors = defaultdict(list)
    for k, row in read(HERE/"sensors.csv", FRAME):
        sensors[k].append(row)
    remaining = {(*k, *window) for k in expected for window in WINDOWS}
    assert sensors.keys() == remaining
    for k, row in read(HERE/"signals.csv", FRAME):
        remaining.remove(k)
        check_signal(k, row, trials[k[:6]], sensors[k], previous[k[:6]])
    assert not remaining
    print("41   Reconstructed 72 wavelength fits from 6,984 complex readings and tested aliases")


if __name__ == "__main__":
    check()
