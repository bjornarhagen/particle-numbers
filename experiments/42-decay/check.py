"""Check action balance, independent radial modes, and decay measurements."""
from collections import defaultdict
import csv
from functools import lru_cache
from itertools import product
from math import asin, ceil, cos, isclose, isfinite, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parent
if not (EXPERIMENTS/"40-emission").is_dir():
    EXPERIMENTS = HERE.parents[1]/"experiments"
sys.path[:0] = [str(EXPERIMENTS/name) for name in
                ("16-profiles", "17-radial", "20-fold", "37-spectrum", "40-emission")]
import decay
import profiles as p
import spectrum


def read(file):
    with file.open() as f:
        for raw in csv.DictReader(f):
            row = {k: float(v) for k, v in raw.items()}
            assert all(isfinite(x) for x in row.values())
            yield row


def derivative(q):
    """Differentiate a periodic family with respect to its launch angle."""
    k = np.fft.fftfreq(len(q), 1/len(q))
    return np.fft.ifft(1j*k[:, None, None]*np.fft.fft(q, axis=0), axis=0).real


def dot(a, b):
    return (a*b).sum(axis=1).mean(axis=0)


def check_balance():
    """The averaged action balance holds site by site in the nonlinear update."""
    h, dt = .25, .1
    r = h*np.arange(1, 22)
    angles = 2*pi*np.arange(64)/64
    rng = np.random.default_rng(42)
    # Exact angular quadrature for all products through degree four.
    wave = np.exp(1j*np.outer(angles, np.arange(5)))
    old, now = np.einsum("ak,ikjr->iajr", wave, rng.normal(size=(2, 5, 3, len(r), 2))
                         @ np.array([.01, .01j])).real
    u = 1+now[:, 0]/r
    v2 = (now[:, 1:]**2).sum(axis=1)/r**2
    force = np.empty_like(now)
    force[:, 0] = r*u*(1-u*u-4.5*v2)
    force[:, 1:] = now[:, 1:]*(4.5*(1-u*u)-1-16*v2)[:, None]
    new = 2*now-old+dt**2*(force+np.diff(np.pad(now, ((0, 0), (0, 0), (1, 1))),
                                        n=2, axis=2)/h**2)
    slope = derivative(now)
    change = (dot(new, slope)-dot(now, derivative(old)))/dt
    flux = -dot(now[:, :, 1:], slope[:, :, :-1])/h
    assert abs(flux).max() > 1e-5
    assert abs(change/dt+np.diff(np.pad(flux, 1))/h).max() < 1e-12


def phase_action(x, y, z, h, dt, theta, delta):
    """Average q(t+dt) dot d q(t)/d angle for the rotating mode."""
    def layer(t):
        a = np.arange(16)[:, None]*pi/8+t*delta
        v = (y*np.cos(a)+1j*z*np.sin(a))*np.exp(1j*t*theta)
        return np.stack([x*np.cos(a), v.real, v.imag], axis=1)

    return 4*pi*h*dot(layer(1), derivative(layer(0))).sum()/dt


def wave_flux(n, k, coef, h):
    """One link, both directions. The phase changes n times as fast as the mode."""
    angle = np.arange(32)[:, None]*pi/16
    outgoing = coef*np.exp(1j*(n*angle-k*h*np.arange(2)))
    incoming = coef*np.exp(1j*(n*angle+k*h*np.arange(2)))

    def flux(v):
        pair = np.stack((v.real, v.imag), axis=1)
        return -4*pi/h*dot(pair[:, :, 1], derivative(pair)[:, :, 0])

    action = flux(outgoing)
    assert action > 0 and isclose(flux(incoming), -action)
    assert isclose(flux(outgoing+.4j*incoming), (1-.4**2)*action)
    charge = -4*pi/h*np.imag(outgoing[:, 0].conj()*outgoing[:, 1]).mean()
    assert isclose(action, n*charge)
    return charge


@lru_cache(None)
def short_box(h, dt, w, shift=1e-6):
    """Use u and the upper and lower v sidebands as the three radial channels."""
    r, u, v, _ = p.at_frequency(w, h, 320 if w == .983 else 192)
    r, u, v = (a[1:-1] for a in (r, u, v))
    theta = 2*asin(w*dt/2)
    gap, _, sigma, _ = spectrum.frequency(r, (u, v), w, dt)
    n = ceil(gap/sigma)
    delta = sigma*dt
    g = 4.5

    def solve(phase, source):
        # Positive Fourier coefficients of u, v and conjugate v after
        # removing the steady rotation. The last two are independent.
        shifts = np.array([phase, theta+phase, theta-phase])
        mass = np.array([2., 1., 1.])-(2*np.sin(shifts/2)/dt)**2
        a, b = mass[0]+3*(u*u-1)+g*v*v, g*u*v
        c, d = g*(u*u-1)+32*v*v, 16*v*v
        matrix = h*h*np.array([[a, b, b], [2*b, c+mass[1], d], [2*b, d, c+mass[2]]])
        matrix = np.moveaxis(matrix, 2, 0).astype(complex)+2*np.eye(3)
        # Choose decreasing tails for closed channels and exp(-ikh) for open.
        x = .5*h*h*mass
        matrix[-1] -= np.diag(1/(1+x+np.sqrt(x*(2+x)+0j)))
        rhs = np.column_stack([np.eye(3), np.zeros(3)]).astype(complex)
        factors = np.empty((len(r), 3, 4), complex)
        last = np.zeros((3, 4), complex)
        for i in range(len(r)-1, -1, -1):
            rhs[:, 3] = h*h*r[i]*source[:, i]+last[:, 3]
            factors[i] = last = np.linalg.solve(matrix[i]-last[:, :3], rhs)
        result = np.empty((len(r)+1, 3), complex)
        result[0] = 0.
        for i, f in enumerate(factors):
            result[i+1] = f[:, :3]@result[i]+f[:, 3]
        return result[1:].T/r

    mode = np.array([u*v, v, v])
    for _ in range(3):
        mode = solve(delta*(1+shift), mode).real
        mode /= p.center(mode)[1:].sum()
    x, y, z = 2*r*mode[0], r*(mode[1]+mode[2]), r*(mode[1]-mode[2])
    action = phase_action(x, y, z, h, dt, theta, delta)
    terms = [np.array([u, v, v]), mode]
    for j in range(2, n+1):
        triples = [abc for abc in product(range(j), repeat=3) if sum(abc) == j]

        def cubic(a, b, c):
            return sum(a[i]*b[l]*c[m] for i, l, m in triples)

        a, b, c = np.swapaxes(terms, 0, 1)
        source = -np.array([cubic(a, a, a)+g*cubic(a, b, c),
                            g*cubic(b, a, a)+16*cubic(b, b, c),
                            g*cubic(c, a, a)+16*cubic(c, b, c)])
        terms.append(solve(j*delta, source))
    k = 2*asin(h/2*sqrt((2*sin((theta+n*delta)/2)/dt)**2-1))/h
    tail = terms[-1][1]*r*np.exp(1j*k*r)
    coef = tail[-1]
    assert np.max(abs(tail[-32:]/coef-1)) < 1e-6
    flux = wave_flux(n, k, coef, h)
    prediction = dict(n=n, sigma=sigma, k=k, coefficient=abs(coef), action=action,
                      flux=flux, slope=n*(n-1)*flux/action)
    charge = 4*pi*h*sin(theta)/dt*np.sum((r*v)**2)
    # At quadrants 0 and 2 the current layer is real. The incoming charge
    # before correction is quadratic in the signed displacement.
    previous = sin(theta)*cos(delta)*y+cos(theta)*sin(delta)*z
    linear = 4*pi*h/dt*np.sum((previous+sin(theta)*y)*r*v)
    quadratic = 4*pi*h/dt*np.sum(previous*y)
    shell = y[round(4/h)-1]/4
    return prediction, charge, abs(shell), linear, quadratic


def check_shift():
    """Quantify sensitivity to the inverse iteration shift used in 40."""
    def slope(shift):
        return short_box(.25, .1, .988, shift)[0]["slope"]

    low, high = slope(1e-6), slope(-1e-6)
    middle = slope(1e-8)
    assert low < middle < high and .00024 < high/low-1 < .00026
    assert abs(middle-.02450031) < 5e-8


def check_peak():
    """Recover a known slowly decaying signal between Fourier bins."""
    t = np.arange(0, 160001, 10)
    for n, cycles in ((2, 39.4), (3, 21.8)):
        rate = 2*pi*cycles/32000
        power = 2*(n-1)
        size = .0004*(1+.01*t/32000)**(-1/power)
        center = .25+size*np.cos(rate*t+.7)
        shell = .15+.6*size*np.sin(rate*t+.3)
        lost = 200/n*(size[0]**2-size**2)
        windows = list(decay.series(t, center, shell, lost))
        assert len(windows) == 4
        for start, stop, freq, a, freq4, b, loss in windows:
            select = (t >= start) & (t <= stop)
            weights = np.sin(pi*(t[select]-start)/(stop-start))**8
            target = np.average(size[select], weights=weights)
            assert abs(freq-rate) < 1e-9 and abs(freq4-rate) < 1e-9
            assert isclose(a, target, rel_tol=1e-7) and isclose(b, .6*target, rel_tol=1e-7)
            assert isclose(loss, np.average(lost[select], weights=weights))
        slope = (windows[-1][3]**(-power)-windows[0][3]**(-power))/96000
        assert isclose(slope, .01/32000/.0004**power, rel_tol=1e-5)


def check_40():
    """The three overlapping windows are diagnostics on each run, not repeats."""
    data = defaultdict(dict)
    for r in read(EXPERIMENTS/"40-emission"/"signals.csv"):
        if r["w"] in (.988, .9895):
            key = tuple(r[k] for k in decay.RUN.split())
            data[key][(r["start"]+r["stop"])/2] = r["size"]
    assert len(data) == 24
    weak = []
    for (h, width, dt, w, scale, quadrant), samples in data.items():
        theory = short_box(h, dt, w)[0]
        assert sorted(samples) == [30000, 45000, 55000]
        pwr = 2*(theory["n"]-1)
        a, b, c = [samples[t]**(-pwr) for t in sorted(samples)]
        error = abs((c-a)/25000/theory["slope"]-1)
        split = max(abs(s/theory["slope"]-1) for s in ((b-a)/15000, (c-b)/10000))
        if w == .988:
            assert error < .00041 and split < .00042
        elif scale == .0004:
            assert error < .021 and split < .041
        else:
            # The smaller n=3 losses are too small to resolve consistently.
            weak.append(error)
    assert len(weak) == 8 and max(weak) > 1


def check_data():
    """Return predictions and trials keyed by their initial data, and ordered windows."""
    expected = set(decay.cases())
    predictions, trials, windows = {}, {}, defaultdict(list)
    for r in read(HERE/"predictions.csv"):
        key = tuple(r[k] for k in decay.KEY.split())
        assert key not in predictions
        predictions[key] = r
        h, _, dt, w = key
        theory = short_box(h, dt, w)[0]
        for k, x in theory.items():
            assert x > 0 and isclose(r[k], x, rel_tol=1e-6), (key, k, r[k], x)
        assert isclose(r["flux"], 4*pi*sin(h*r["k"])/h*r["coefficient"]**2)
        assert isclose(r["slope"]*r["action"], r["n"]*(r["n"]-1)*r["flux"])
    assert len(predictions) == 13 and predictions.keys() == {key[:4] for key in expected}
    for r in read(HERE/"trials.csv"):
        key = tuple(r[k] for k in decay.RUN.split())
        assert key not in trials
        trials[key] = r
        h, _, dt, w, amp, phase = key
        _, q, _, linear, quadratic = short_box(h, dt, w)
        assert phase in (0, 2)
        before = q+(1-phase)*amp*linear+amp*amp*quadratic
        assert abs(r["q"]-q) < 1e-8 and abs(r["corrected"]-q) < 1e-8
        assert abs(r["before"]-before) < 1e-8
        # The absorber records signed charge. A transient can give a negative total.
        assert 0 <= r["error"] < 1e-7 and abs(r["removed"]) < q
    assert len(trials) == 40 and trials.keys() == expected
    for r in read(HERE/"windows.csv"):
        key = tuple(r[k] for k in decay.RUN.split())
        windows[key].append(r)
        h, _, dt, w, amp, _ = key
        pred, q, shell, _, _ = short_box(h, dt, w)
        assert abs(r["lost"]) < q and r["stop"] == r["start"]+32000
        assert .9 < r["rate"]/pred["sigma"] < 1.1
        assert abs(r["rate4"]-r["rate"]) < 1e-6
        assert .8 < r["size"]/amp < 1.2 and .8 < r["size4"]/(amp*shell) < 1.2
    assert windows.keys() == expected
    for series in windows.values():
        series.sort(key=lambda x: x["start"])
        assert [r["start"] for r in series] == [32000, 64000, 96000, 128000]
    return predictions, trials, dict(windows)


def trends(predictions, trials, windows):
    losses = defaultdict(list)
    for key, series in windows.items():
        h, width, _, w, a, _ = key
        t = predictions[key[:4]]
        n = int(t["n"])
        times = np.array([(r["start"]+r["stop"])/2 for r in series])
        times -= times.mean()

        def slope(values):
            return times@(values-values[0])/(times@times)

        size, shell, lost = (np.array([r[k] for r in series]) for k in ("size", "size4", "lost"))
        assert trials[key]["error"] < 2e-11
        drop = 1-size[-1]/size[0]
        assert 0 < drop < .0008
        assert abs((1-shell[-1]/shell[0])/drop-1) < .0002
        decay_ratio = slope(size**(2-2*n))/t["slope"]
        charge_ratio = slope(lost)/(t["flux"]*np.mean(size**(2*n)))
        if n == 2:
            assert abs(decay_ratio-1) < .00114 and abs(charge_ratio-1) < .00082
        else:
            assert n == 3 and abs(decay_ratio-1) < .018
            assert 1.05 < charge_ratio < 2.54
        if h == .25 and width == 896:
            losses[w, a].append((drop, slope(lost)))

    for w in {key[0] for key in losses}:
        high, low = [np.mean(losses[w, a], axis=0) for a in (.0008, .0004)]
        drop, flux = high/low
        if w < .989:
            assert 3.998 < drop < 4.001 and 15.98 < flux < 16.01
        else:
            assert 16.3 < drop < 16.4 and 35 < flux < 56


def check():
    check_balance()
    check_peak()
    check_shift()
    check_40()
    predictions, trials, windows = check_data()
    trends(predictions, trials, windows)
    print(f"42   Verified phase action, {len(predictions)} outgoing waves and {len(trials)} releases")


if __name__ == "__main__":
    check()
