"""Check the new preparation against the same 97 sensors and windows as 41."""
from collections import defaultdict
from importlib.util import module_from_spec, spec_from_file_location
from math import asin, isclose, pi, sin
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent/"41-wavelength"
sys.path[:0] = [str(HERE.parent/name) for name in
                ("41-wavelength", "16-profiles", "17-radial", "20-fold", "37-spectrum",
                 "40-emission", "42-decay", "44-start")]
import prepare
import wavelength

# Reuse the independent reconstruction from 41, including its short-lag check.
spec = spec_from_file_location("spatial_checks", PREVIOUS/"check.py")
spatial = module_from_spec(spec)
spec.loader.exec_module(spatial)


def launches():
    original = dict(spatial.read(PREVIOUS/"trials.csv", spatial.KEY))
    prepared = {}
    for key, row in spatial.read(HERE/"corrections.csv", prepare.decay.KEY):
        h, _, dt, w = key
        assert key not in prepared
        info, corrections = prepare.prepare(h, 320, dt, w)
        for name, value in zip(prepare.COLUMNS.split(), corrections, strict=True):
            assert isclose(row[name], value, rel_tol=1e-7)
        prepared[key] = info
    assert prepared.keys() == {key[:4] for key in original}
    trials = {}
    for key, row in spatial.read(HERE/"trials.csv", spatial.KEY):
        h, width, dt, w, a, j = key
        assert key not in trials
        trials[key] = row
        ref = original[key]
        for k in ("q", "n", "sigma", "linear_k", "coefficient_real", "coefficient_imag"):
            assert isclose(row[k], ref[k], rel_tol=1e-10)
        before = prepare.layers(prepared[key[:4]], dt, w, a, j*pi/2)[-1][1]
        assert abs(before-row["before"]) < 1e-9
        assert abs(before-row["q"]) < .2*abs(ref["before"]-ref["q"])
        assert abs(row["q"]-row["corrected"]) < 1e-9 and 0 <= row["error"] < 1e-9
    assert trials.keys() == original.keys() == set(wavelength.cases())
    return trials


def wave(key, row, reference, trial, readings):
    h, width, dt, w, a, j, start, stop, taper = key
    rate, n = row["rate"], trial["n"]
    assert 0 < row["carrier"]-2*asin(w*dt/2)/dt < 1e-5
    assert .94 < rate/trial["sigma"] < 1
    assert abs(row["size"]/a-1) < abs(reference["size"]/a-1)
    assert isclose(abs(spatial.number(row, "norm_")), row["size"]**n, rel_tol=1e-10)
    f = row["carrier"]+n*rate
    assert isclose(f, row["frequency"])
    distance = f-2*asin(dt/2)/dt
    assert abs(distance-row["distance"]) < 1e-13 and 0 < distance < rate
    k = row["predicted_k"]
    assert 0 < k*h < pi and row["order"] == n
    assert abs((2*sin(f*dt/2)/dt)**2-1-(2*sin(k*h/2)/h)**2) < 1e-12
    measured, _, out, residual = spatial.reconstruct(row, readings)
    if stop-start != 480000:
        return
    assert abs(row["size"]/a-1) < .0033
    delta = abs(measured/k-1)
    error = abs(out/spatial.number(trial, "coefficient_")-1)
    if n == 5:
        assert delta < 4e-7 and residual < 8e-6 and .0348 < error < .035
    elif n == 7 and a == .0003:
        assert delta < 9e-5 and residual < .0012 and .234 < error < .24
    elif n == 7:
        assert .0008 < delta < .0021 and .017 < residual < .021
        assert .13 < error < .24
    elif h == .25 and a == .0003:
        assert .099 < delta < .18 and error > 10
    elif h == .25:
        assert .043 < delta < .122 and error > 1.5
    else:
        assert delta < .0045 and .46 < error < .53 and residual < .025


def check():
    trials = launches()
    previous = dict(spatial.read(PREVIOUS/"signals.csv", spatial.FRAME))
    readings = defaultdict(list)
    for key, row in spatial.read(HERE/"sensors.csv", spatial.FRAME):
        readings[key].append(row)
    assert readings.keys() == previous.keys()
    for key, row in spatial.read(HERE/"signals.csv", spatial.FRAME):
        wave(key, row, previous.pop(key), trials[key[:6]], readings[key])
    assert not previous
    print("45   Checked all 12 corrected launches and reconstructed 72 distant wave fits")


if __name__ == "__main__":
    check()
