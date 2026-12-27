"""Check the initial layers against the equations and compare all matched releases."""
from collections import defaultdict
import csv
from math import asin, cos, isclose, isfinite, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent/"42-decay"
sys.path[:0] = [str(HERE.parent/name) for name in
                ("16-profiles", "17-radial", "20-fold", "37-spectrum", "40-emission", "42-decay")]
import prepare


def rows(folder, name, fields):
    with (folder/name).open() as file:
        for raw in csv.DictReader(file):
            row = {k: float(v) for k, v in raw.items()}
            assert all(isfinite(v) for v in row.values())
            yield tuple(row[k] for k in fields.split()), row


def tangent(h, dt, w, dw):
    def point(v):
        r, x, y, _ = prepare.p.at_frequency(v, h, 320)
        q = 4*pi*h*v*sqrt(1-(v*dt/2)**2)*np.sum((r*y)**2)
        freq = prepare.spectrum.frequency(r[1:-1], (x[1:-1], y[1:-1]), v, dt)[2]
        return np.array([q, freq])
    return (point(w+dw)-point(w-dw))/(2*dw)


def residual(info, d, w, scale, phase):
    """Test the full update through second order, before the last charge correction."""
    r, u, v, sigma, mode, mean, second, drift = info
    h = r[1]
    theta = 2*asin(w*d/2)
    x, y, z = mode
    a, b, c = second

    def layer(j):
        angle = phase+j*sigma*d
        A = scale*cos(angle)
        B = scale*sin(angle)
        X = A*x+scale**2*mean[0]+(A*A-B*B)*a
        Y = A*y+scale**2*mean[1]+(A*A-B*B)*b
        Z = B*z+2*A*B*c
        q = r*(u-1+np.pad(X, 1))
        s = r*(v+np.pad(Y+1j*Z, 1))*np.exp(1j*j*(theta+d*drift*scale**2))
        return np.array([q, s.real, s.imag])

    new, now, old = layer(1), layer(0), layer(-1)
    a0, a1, a2 = now[:, 1:-1]
    radius = r[1:-1]
    field = 1+a0/radius
    power = (a1*a1+a2*a2)/radius**2
    force = np.diff(now, n=2, axis=1)/h**2
    force[0] += radius*field*(1-field*field-4.5*power)
    force[1:] += now[1:, 1:-1]*(4.5*(1-field*field)-1-16*power)
    imbalance = (new+old-2*now)[:, 1:-1]/d**2-force
    charge = 4*pi*h*(old[1]@now[2]-old[2]@now[1])/d
    return imbalance[:, :round(96/h)], charge


def even_part(info, dt, w, phase):
    base, charge = residual(info, dt, w, 0., phase)

    def estimate(a):
        x, q = residual(info, dt, w, a, phase)
        y, p = residual(info, dt, w, -a, phase)
        return (.5*(x+y)-base)/a**2, (.5*(q+p)-charge)/a**2

    x, q = estimate(.0002)
    y, p = estimate(.0001)
    return np.max(abs((4*y-x)/3)), (4*p-q)/3


def check_theory(predictions):
    cases = {}
    for key, data in rows(HERE, "corrections.csv", prepare.decay.KEY):
        assert key in predictions and key not in cases
        h, _, d, w = key
        info, theory = prepare.prepare(h, 320, d, w)
        for name, expected in zip(prepare.COLUMNS.split(), theory, strict=True):
            assert isclose(data[name], expected, rel_tol=1e-7)
        cases[key] = info
        derivative, freq_derivative = (4*tangent(h, d, w, 1e-6)-tangent(h, d, w, 2e-6))/3
        assert isclose(data["derivative"], derivative, rel_tol=1e-7)
        shift = predictions[key]["action"]*freq_derivative/derivative
        assert isclose(data["drift"], shift, rel_tol=3e-6)
        assert abs(data["fixed_change"]+data["dw"]*data["derivative"]) < 1e-9
        # Residual after cancelling the even second-order forces. Average
        # both quadratures for the mean charge before the final correction.
        errors = [even_part(info, d, w, phase) for phase in (0, pi/3, pi/2)]
        assert max(r[0] for r in errors) < 4e-5
        assert max(abs(r[1]) for r in errors) < .03
        assert abs(errors[0][1]+errors[2][1]) < 1e-4
    assert len(cases) == 6
    return cases


def trends(points, pred):
    size, shell, lost = (np.array([r[k] for r in points]) for k in ("size", "size4", "lost"))

    def fit(x):
        # Equally spaced least-squares slope in four windows.
        return (3*(x[-1]-x[0])+x[2]-x[1])/320000

    drop = 1-size[-1]/size[0]
    assert 0 < drop < 2e-6 and abs((1-shell[-1]/shell[0])/drop-1) < .0002
    rate = fit(lost)
    return drop, rate, fit(size**-4)/pred["slope"], rate/(pred["flux"]*np.mean(size**6))


def check():
    predictions = dict(rows(PREVIOUS, "predictions.csv", prepare.decay.KEY))
    cases = check_theory(predictions)
    base = dict(rows(PREVIOUS, "trials.csv", prepare.decay.RUN))
    complete = {k for k in base if predictions[k[:4]]["n"] == 3}
    assert set(prepare.cases()) == complete and len(complete) == 18
    for key, r in rows(HERE, "trials.csv", prepare.decay.RUN):
        complete.remove(key)
        _, _, d, w, scale, j = key
        ref = base[key]
        assert abs(r["q"]-ref["q"]) < 1e-10 and abs(r["corrected"]-r["q"]) < 1e-10
        assert 0 <= r["error"] < 2e-11 and 0 < r["removed"] < 2e-10
        before = prepare.layers(cases[key[:4]], d, w, scale, j*pi/2)[-1][1]
        assert abs(r["before"]-before) < 1e-9
        assert abs(r["before"]-r["q"]) < .06*abs(ref["before"]-ref["q"])
    assert not complete
    windows, original = defaultdict(list), defaultdict(list)
    for folder, table in ((HERE, windows), (PREVIOUS, original)):
        for key, r in rows(folder, "windows.csv", prepare.decay.RUN):
            table[key].append(r)
    assert windows.keys() == set(prepare.cases())
    means = defaultdict(list)
    for key, series in windows.items():
        h, width, _, w, scale, _ = key
        pred = predictions[key[:4]]
        assert [r["start"] for r in series] == [32000, 64000, 96000, 128000]
        for r in series:
            assert r["stop"] == r["start"]+32000
            assert .99 < r["rate"]/pred["sigma"] < 1.01
            assert abs(r["rate4"]-r["rate"]) < 1e-7
            assert abs(r["size"]/scale-1) < .00013
        drop, rate, damping, flux = trends(series, pred)
        old = trends(original[key], pred)[-1]
        assert abs(damping-1) < .025
        assert .998 < flux < 1.014 and old > 1.05
        if h == .25 and width == 896:
            means[w, scale].append((drop, rate))
    for w in (.9893, .9895, .98955):
        high, low = [np.mean(means[w, a], axis=0) for a in (.0008, .0004)]
        decay, flux = high/low
        assert 16.10 < decay < 16.15 and 64.38 < flux < 64.56
    print("44   Verified second-order launch corrections and 18 matched charge and amplitude trends")


if __name__ == "__main__":
    check()
