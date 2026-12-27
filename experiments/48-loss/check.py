"""Check the plan, launch charges, line projections and signed spatial currents."""
from collections import defaultdict
import csv
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import asin, asinh, isclose, isfinite, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/name) for name in
                ("16-profiles", "17-radial", "20-fold", "37-spectrum",
                 "40-emission", "42-decay", "44-start")]
import loss
import report

# Reuse 42's independent solution in upper and lower frequency components.
spec = spec_from_file_location("decay_checks", HERE.parent/"42-decay"/"check.py")
decay_checks = module_from_spec(spec)
spec.loader.exec_module(decay_checks)

GRID = "h width dt w"
KEY = GRID+" amplitude quadrant"
META = "start stop carrier rate size order distance"
COLUMNS = {
    "forecasts": GRID+" n sigma k coefficient action flux slope",
    "starts": KEY+" q before corrected error removed",
    "windows": KEY+" start stop rate size rate4 size4 lost",
    "spectra": KEY+" "+META+" offset radius left_re left_im right_re right_im current",
}
RADII = (224, 256, 288, 320)
BANDS = (-1., -.25, 0., .25, 1.)
INTERVALS = ((32000, 160000), (160000, 288000))


def check_projection():
    """Five tones with independent phases, including a closed line and a standing wave."""
    h, dt, w = .25, .1, .98945
    t = np.arange(160000, 288001, 10)
    tau = t-224000
    # All frequency differences span integer cycles, beyond the taper's four bins.
    carrier = 2*asin(w*dt/2)/dt+1.7e-6
    rate = 2*pi*92/128000
    center = (.24+.0006*np.cos(rate*tau+.37))*np.exp(1j*(carrier*t-.8))
    x = np.array([r+d for r in RADII for d in (0, h)])
    field = np.zeros((len(t), len(x)), complex)
    targets = {}
    pairs = ((1, 0), (.7, 0), (1, .37j), (0, .9), (1, -1j))
    for offset, (out, back) in zip(BANDS, pairs, strict=True):
        frequency = carrier+(3+offset)*rate
        k2 = (2*sin(frequency*dt/2)/dt)**2-1
        factor = 1e-8*np.exp(1j*(.74+offset))
        if offset == -1:
            decay = 2*asinh(.5*h*sqrt(-k2))/h
            wave = factor*np.exp(-decay*(x-x[0]))
            current = 0.
        else:
            k = 2*asin(.5*h*sqrt(k2))/h
            wave = factor*(out*np.exp(-1j*k*x)+back*np.exp(1j*k*x))
            current = 4*pi*sin(k*h)/h*abs(factor)**2*(abs(out)**2-abs(back)**2)
        field += np.outer(np.exp(1j*frequency*tau), wave)
        for radius, ends in zip(RADII, wave.reshape(-1, 2), strict=True):
            targets[offset, radius] = (*ends, current)

    for row in loss.project(t, center, field, h, dt, w, 3):
        start, stop, f, sigma, size, order, distance, offset, radius, a, b, c, d, value = row
        assert (start, stop) == INTERVALS[1] and order == 3 and distance > 0
        assert abs(f-carrier) < 1e-12 and abs(sigma-rate) < 1e-10
        assert abs(size-.0006) < 1e-13
        left, right, current = targets.pop((offset, radius))
        assert abs(complex(a, b)-left) < 1e-15 and abs(complex(c, d)-right) < 1e-15
        assert abs(value-current) < 1e-23
    assert not targets
    # Give the detector the wrong nominal order. The measured edge must stay put.
    shifted = list(loss.project(t, center, field, h, dt, w, 2))
    assert len(shifted) == 20 and all(row[5] == 3 and row[6] < 0 for row in shifted)


def read(folder, name):
    with (folder/(name+".csv")).open() as file:
        reader = csv.reader(file)
        fields = COLUMNS[name].split()
        assert next(reader) == fields
        for line in reader:
            row = dict(zip(fields, map(float, line), strict=True))
            assert all(isfinite(v) for v in row.values())
            key = GRID if name == "forecasts" else KEY
            yield tuple(row[k] for k in key.split()), row


@lru_cache(None)
def profile(h, dt, w):
    info, _ = loss.forecast((h, 192, dt, w))
    return info


def initial_charge(key):
    """Build both complex layers before the last charge adjustment."""
    h, _, dt, w, amplitude, quadrant = key
    r, _, v, sigma, mode, *corrections = profile(h, dt, w)
    if not corrections:
        mode = 2*mode
    turn = 2*asin(w*dt/2)
    if corrections:
        mean, second, drift = corrections
        turn += dt*drift*amplitude**2

    def layer(i):
        b = amplitude*np.exp(1j*(quadrant*pi/2+i*sigma*dt))
        z = v[1:-1]+mode[1]*b.real+1j*mode[2]*b.imag
        if corrections:
            z += amplitude**2*mean[1]+second[1]*(b*b).real+1j*second[2]*(b*b).imag
        return r[1:-1]*z*np.exp(1j*i*turn)

    return 4*pi*h/dt*np.vdot(layer(-1), layer(0)).imag


def check_run(key, start, windows, spectra):
    h, _, dt, w, amp, _ = key
    theory, q, shell, _, _ = decay_checks.short_box(h, dt, w)
    assert abs(start["q"]-q) < 1e-8 and abs(start["corrected"]-q) < 1e-8
    assert abs(start["before"]-initial_charge(key)) < 1e-9
    assert 0 <= start["error"] < 1e-7 and abs(start["removed"]) < q
    assert sorted(r["start"] for r in windows) == list(range(32000, 288000, 32000))
    for r in windows:
        assert r["stop"] == r["start"]+32000 and abs(r["lost"]) < q
        assert .9 < r["rate"]/theory["sigma"] < 1.1
        assert abs(r["rate"]-r["rate4"]) < 1e-6
        assert .8 < r["size"]/amp < 1.2 and .8 < r["size4"]/(amp*shell) < 1.2

    expected = set(product(INTERVALS, BANDS, RADII))
    metadata = {}
    for r in spectra:
        interval = r["start"], r["stop"]
        expected.remove((interval, r["offset"], r["radius"]))
        meta = tuple(r[k] for k in META.split())
        assert meta == metadata.setdefault(interval, meta)
        # Polarization identity for the signed current. Include roundoff from
        # subtracting two close powers, even for a line with zero net flux.
        a = complex(r["left_re"], r["left_im"])
        b = complex(r["right_re"], r["right_im"])
        current = pi/h*(abs(a+1j*b)**2-abs(a-1j*b)**2)
        assert abs(current-r["current"]) <= 1e-13*(abs(a)**2+abs(b)**2)/h
    assert not expected
    for lo, hi, carrier, rate, size, order, distance in metadata.values():
        group = [r for r in windows if lo <= r["start"] < hi]
        for name, value in (("size", size), ("rate", rate)):
            assert isclose(value, np.mean([r[name] for r in group]), rel_tol=.01)
        threshold = 2*asin(dt/2)/dt
        assert order.is_integer() and carrier+(order-1)*rate < threshold <= carrier+order*rate
        assert abs(carrier+theory["n"]*rate-threshold-distance) < 1e-13


def check_data(folder=HERE):
    cases = set(product((.25,), (896,), (.1,), (.9875, .98945, .98985),
                        (.0004, .0006, .0008), range(4)))
    cases.update(product((.25,), (896, 1280), (.1,), (.989073,), (.0004, .0008), (0, 2)))
    assert sorted(cases) == sorted(loss.cases()) and len(cases) == 44
    grids = {key[:4] for key in cases}
    for grid, r in read(folder, "forecasts"):
        grids.remove(grid)
        h, _, dt, w = grid
        theory = decay_checks.short_box(h, dt, w)[0]
        for k, x in theory.items():
            assert isclose(r[k], x, rel_tol=1e-6), (grid, k, r[k], x)
    assert not grids
    windows, spectra = defaultdict(list), defaultdict(list)
    for name, groups in (("windows", windows), ("spectra", spectra)):
        for key, r in read(folder, name):
            groups[key].append(r)
    assert windows.keys() == spectra.keys() == cases
    for key, r in read(folder, "starts"):
        cases.remove(key)
        check_run(key, r, windows[key], spectra[key])
    assert not cases


def check_results():
    """Regression checks on the recorded results, including failed predictions."""
    data = list(report.measurements())
    spectra = report.group(HERE, "spectra", report.KEY+["start"])
    assert len(data) == 88
    for start in (32000, 160000):
        section = [r for r in data if r["start"] == start]
        for n in (2, 3, 4):
            regular = [r for r in section if r["n"] == n and r["w"] != report.EDGE]
            assert len(regular) == 12
            passed = 0
            for r in regular:
                lines = spectra[tuple(r[k] for k in report.KEY+["start"])]
                # Test each radius separately in case their average masks a miss.
                for a in RADII:
                    j = {s["offset"]: s["current"] for s in lines if s["radius"] == a}
                    good = (j[0] > 0 and abs(j[0]/r["forecast"]-1) <= .1 and
                            abs(j[0]/r["sink"]-1) <= .1 and
                            j[0] >= 10*max(abs(j[o]) for o in (-1, -.25, .25)))
                    assert good == (r["positive"] and r["budget"] and r["predicted"] and r["dominant"])
                passed += good
            early = start == 32000
            assert passed == (12 if n < 4 else 2 if early else 6)
            scores = []
            for metric in ("drop", "sink", "line"):
                target = 2*n-2 if metric == "drop" else 2*n
                fits = [report.power([r for r in regular if r["quadrant"] == q], metric)
                        for q in range(4)]
                scores.append(sum(abs(f-target) <= .25 for f in fits))
            assert scores == ([4, 4, 4] if n < 4 else [0, 1 if early else 2, 4])
        edge = [r for r in section if r["w"] == report.EDGE]
        assert len(edge) == 8
        assert all(r["order"] == (2 if r["amplitude"] == .0004 else 3) for r in edge)
        if start == 160000:
            assert all(not r["budget"] and not r["predicted"] for r in edge)


def check():
    check_projection()
    check_data()
    check_results()
    print("48   Verified 5 forecasts, 44 launches, 352 windows and 1,760 signed line currents")


if __name__ == "__main__":
    check()
