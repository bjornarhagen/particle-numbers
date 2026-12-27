"""Recover the ringing measurements and test fixed-frequency forecasts."""
from collections import defaultdict
import csv
from math import asin, isclose, isfinite, pi, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"16-profiles"))
import profiles as p


BASE = (.25, 320, .1)
FINE = (.125, 320, .05)
SHARED = (.988, .982, .978, .9765, .974, .970, .940)
TIMES = np.arange(0., 24001., 10.)
WINDOWS = (1000, 10000, 20000)
KEY = "h width dt w kick"


def read(path, fields):
    with path.open() as file:
        for raw in csv.DictReader(file):
            r = {k: float(v) for k, v in raw.items() if v}
            assert all(isfinite(x) for x in r.values())
            yield tuple(r[k] for k in fields.split()), r


def check_launch(key, row, initial, modes, shapes):
    h, width, dt, w, kick = key
    # Compare with the matched exterior prediction of 37 on a smaller domain.
    ref = modes[h, 128, dt, w]
    assert abs(row["q"]-ref["q"]) < 1e-7
    assert 0 <= row["error"] < 1e-7
    assert isclose(row["gap"], 2*(asin(dt/2)-asin(w*dt/2))/dt)
    for field, name in (("predicted", "frequency"), ("length", "length")):
        assert (field in row) == (ref["count"] == 2)
        if field in row:
            assert isclose(row[field], ref[name], rel_tol=1e-7)

    if (h, w) not in shapes:
        shapes[h, w] = p.at_frequency(w, h, 128)
    r, _, v, _ = shapes[h, w]
    phi = r*v
    assert abs(row["center_start"]-v[0]) < 1e-9
    charge = 4*pi*h*w*sqrt(1-(w*dt/2)**2)*(phi@phi)
    assert abs(charge-row["q"]) < 1e-7
    # The initial two-time-layer Q12 includes half a time step of current.
    # Only the two bonds touching the half-weight node at r=12 survive.
    i = round(12/h)
    flux = phi[1:]*phi[:-1]*np.sin(kick*np.diff(r*r/(100+r*r)))
    assert initial[0] == 0
    assert abs(initial[1]+pi*dt*(flux[i-1]+flux[i])/(h*kick)) < 1e-8


def series(y, row, suffix):
    for t, field in zip(WINDOWS, ("early", "mid", "late")):
        sample = y[(TIMES >= t) & (TIMES < t+4000)]
        assert len(sample) == 400
        assert isclose(np.std(sample), row[field+suffix], rel_tol=1e-9)
    segment = y[TIMES >= 8000]
    n = 65536
    power = abs(np.fft.rfft(np.hanning(len(segment))*(segment-segment.mean()), n))**2
    i = np.argmax(power)
    spacing = 2*pi/(10*n)
    assert isclose(spacing*i, row["frequency"+suffix], abs_tol=1e-12)
    # Full width of the contiguous half-power region around the highest bin.
    below = np.flatnonzero(power < power[i]/2)
    j = np.searchsorted(below, i)
    assert 0 < j < len(below)
    return (below[j]-below[j-1]-1)*spacing


def forecast(y, frequency, exponent):
    t, values = TIMES[800:], y[800:]
    design = np.column_stack((np.cos(frequency*t), np.sin(frequency*t)))
    design *= (t[:, None]/8000)**(-exponent)
    train = t < 16000
    weights = np.linalg.lstsq(design[train], values[train], rcond=None)[0]
    residual = values[~train]-design[~train]@weights
    return sqrt(np.mean(residual**2))/np.std(values[~train])


def compare(rows, history, widths):
    def trial(w, radius=1536):
        return rows[.25, radius, .1, w, .0002]

    def ratio(w, radius=1536):
        row = trial(w, radius)
        return row["late12"]/row["early12"]

    for w in SHARED:
        main, small = (*BASE, w, .0002), (*BASE, w, .0001)
        for a, b in zip(history[main], history[small]):
            assert np.linalg.norm(a-b) < 4e-5*np.linalg.norm(a)
        for field in ("early12", "mid12", "late12"):
            assert abs(rows[main][field]/rows[*FINE, w, .0002][field]-1) < .018
        for radius in (1024, 1536):
            key = (.25, radius, .1, w, .0002)
            row = rows[key]
            assert .00055 < widths[key] < .00058
            if "predicted" in row:
                separation = row["gap"]-row["predicted"]
                assert (separation > widths[key]) == (w >= .982)
            if w >= .982:
                assert abs(row["frequency12"]-row["predicted"]) < 5e-6
                assert .98 < ratio(w, radius) < 1.04
            if w <= .9765:
                assert abs(row["frequency12"]-row["gap"]) < 2e-5
                assert row["frequency"] > 1.5*row["frequency12"]
    assert 5300 < trial(.9765)["length"] < 5400
    assert 0 < trial(.9765)["gap"]-trial(.9765)["predicted"] < 2e-8
    assert .72 < ratio(.978) < .74 and .33 < ratio(.9765) < .35
    assert .85 < ratio(.970, 320) < .91 and .73 < ratio(.970, 512) < .76
    assert .037 < ratio(.970, 1024) < .038 and .044 < ratio(.970) < .045
    assert .90 < ratio(.94, 512) < .91 and .028 < ratio(.94) < .029

    for w, exponent in ((.9765, .5), (.94, 1.5)):
        envelope = [sqrt(np.mean(TIMES[(TIMES >= t) & (TIMES < t+4000)]**(-2*exponent)))
                    for t in WINDOWS]
        row = trial(w)
        for field, target in zip(("mid12", "late12"), envelope[1:]):
            assert isclose(row[field]/row["early12"], target/envelope[0], rel_tol=.025)

    # Compare fixed-frequency templates on the second half of the record.
    for radius in (1024, 1536):
        for w in SHARED:
            row = trial(w, radius)
            y = history[.25, radius, .1, w, .0002][1]
            fixed, slow, fast = (forecast(y, row["gap"], a) for a in (0, .5, 1.5))
            if "predicted" in row:
                trapped = forecast(y, row["predicted"], 0)
            if w >= .982:
                assert trapped < .004 and min(fixed, slow, fast) > .98
            elif w == .978:
                assert .09 < trapped < .11 and min(fixed, slow, fast) > .48
            elif w == .9765:
                assert .30 < fixed < .32 and abs(trapped-fixed) < .001
                assert .007 < slow < .019 and fast > .45
            else:
                assert fast < slow < fixed and fast < .43


def check():
    modes = dict(read(HERE.parent/"37-spectrum"/"modes.csv", "h width dt w"))
    expected = {(*grid, w, .0002) for grid in (BASE, FINE, (.25, 512, .1),
                                               (.25, 1024, .1), (.25, 1536, .1)) for w in SHARED}
    expected.update((*BASE, w, .0002) for w in (.989, .984, .980, .977, .976, .96))
    expected.update((*BASE, w, .0001) for w in SHARED)
    rows, traces = {}, defaultdict(list)
    for key, row in read(HERE/"trials.csv", KEY):
        assert key not in rows
        rows[key] = row
    for key, row in read(HERE/"history.csv", KEY):
        traces[key].append([row[k] for k in ("time", "center", "inner")])
    assert rows.keys() == traces.keys() == expected and len(rows) == 48
    shapes, history, widths = {}, {}, {}
    for key, row in rows.items():
        t, center, inner = np.array(traces[key]).T
        assert np.array_equal(t, TIMES)
        check_launch(key, row, (center[0], inner[0]), modes, shapes)
        history[key] = (center, inner)
        series(center, row, "")
        widths[key] = series(inner, row, "12")
    compare(rows, history, widths)
    print("38   Verified all 48 paired histories, spectra, window amplitudes and late forecasts")


if __name__ == "__main__":
    check()
