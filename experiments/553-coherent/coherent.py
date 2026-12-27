"""Single-launch fringes on two rings via Fourier propagation."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from math import pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"source551.py"
if not SOURCE.is_file():
    SOURCE = HERE.parent/"551-packets"/"packets.py"
SPEC = spec_from_file_location("source551", SOURCE)
pulse = module_from_spec(SPEC)
SPEC.loader.exec_module(pulse)

COLS = ("mode R l total re im even even_re even_im odd_re odd_im "
        "mask mask_re mask_im").split()
PHASES = np.exp(1j*np.arange(16)*pi/8)


def launch(mode, radius, count):
    angle = np.arange(count)*(2*pi/count)
    u = np.stack([np.exp(1j*radius*angle)]*2)
    a = .38+.32*np.cos(angle)
    b = a if mode == 2 else .38-.32*np.cos(angle+(pi/4 if mode == 3 else 0))
    v = np.array([a, b])*u
    speed = sqrt(2+16*.38**2) if mode == 4 else np.sqrt(2+16*np.abs(v)**2)
    return np.array([u, v, 1j*u, 1j*speed*v])


def conserved(state, k, g):
    u, v, p, q = state
    grad = np.fft.ifft(1j*k*np.fft.fft(state[:2]))
    quadratic = (np.sum(np.abs(grad)**2, axis=0)+np.abs(p)**2+np.abs(q)**2)/2
    s = np.abs(v)**2
    pot = ((1-np.abs(u)**2-g*s)**2+(16-g*g)*s*s)/4+s/2
    return np.mean([quadratic+pot, (u.conj()*p).imag, (v.conj()*q).imag], axis=-1)


def coefficient(pair, total, weight=1.):
    a, b = pair
    frac = np.mean(weight*(np.abs(a)**2+np.abs(b)**2))/total
    c = 2*np.mean(weight*a.conj()*b)/total
    return frac, c


def scan(pair, total, coeff, weight=1.):
    a, b = pair
    w, c = coeff
    readings = []
    for phase in PHASES:
        plus = np.mean(weight*np.abs(a+phase*b)**2)/(2*total)
        minus = np.mean(weight*np.abs(a-phase*b)**2)/(2*total)
        assert abs(plus+minus-w) < 1e-8
        assert abs(plus-minus-(phase*c).real) < 1e-8
        readings.append((plus, minus))
    return np.array(readings)


def measure(state, mode):
    u, v = state[:2]
    n = u.shape[1]
    total = np.mean(np.sum(np.abs(u)**2, axis=0))
    _, c = coefficient(u, total)
    raw = scan(u, total, (1, c))
    half = np.roll(u, n//2, axis=-1)
    even, odd = (u+half)/2, (u-half)/2
    w, ce = coefficient(even, total)
    wo, co = coefficient(odd, total)
    groups = scan(even, total, (w, ce))+scan(odd, total, (wo, co))
    assert np.max(np.abs(groups-raw)) < 1e-8
    intensity = np.abs(v)**2
    denominator = intensity.sum(axis=0)
    mask = np.divide(intensity[0], denominator, where=denominator != 0,
                     out=np.full(n, .5))
    z, cm = coefficient(u, total, mask)
    zm, complement = coefficient(u, total, 1-mask)
    selected = scan(u, total, (z, cm), mask)
    other = scan(u, total, (zm, complement), 1-mask)
    assert np.max(np.abs(selected+other-raw)) < 1e-8
    # Replacing all site weights by a single number cannot improve contrast.
    mu = mask.mean()
    same = scan(u, total, (mu, mu*c), mu)
    assert np.max(np.abs(same-mu*raw)) < 1e-8
    if mode in (0, 1, 4):
        shifted = np.roll(state[:, 0], n//2, axis=-1)
        assert np.max(np.abs(state[:, 1]-shifted)) < 1e-8
        assert max(abs(c.imag), abs(w-(1+c)/2), abs(ce-w), abs(co+1-w),
                   abs(z-.5), abs(complement-cm.conjugate())) < 1e-8
    if mode in (1, 2):
        assert abs(c-1) < 1e-8
    return np.array([total, c.real, c.imag, w, ce.real, ce.imag, co.real, co.imag,
                     z, cm.real, cm.imag])


def simulate(mode, radius, level):
    n = radius*64*level
    rate = 64*level
    k = np.fft.fftfreq(n, radius/n)
    g = 0 if mode == 1 else 2
    state = launch(mode, radius, n)
    before = conserved(state, k, g)
    a = 1/(2-2**(1/3))
    b = 1-2*a
    stages = [(x/rate, pulse.wave_step(k, x/rate)) for x in (a, b, a)]
    records = []
    drift = 0.
    for l in range(225):
        if l:
            for _ in range(rate//16):
                for step, wave in stages:
                    pulse.kick(state, step/2, g)
                    pulse.drift(state, wave)
                    pulse.kick(state, step/2, g)
        records.append(measure(state, mode))
        drift = max(drift, np.max(np.abs(conserved(state, k, g)-before)))
    return np.array(records), drift


def describe(mode, radius, data):
    values = data[:, 1]
    crossings = np.flatnonzero(values[:-1]*values[1:] <= 0)
    index = np.argmin(np.hypot(values, data[:, 2]))
    print(mode, radius, "first crossing left l", crossings[:1].tolist(),
          "minimum contrast l", int(index), "signed C", data[index, 1:3])
    if mode == 0:
        close = np.flatnonzero(np.abs(values) < .03)
        if len(close):
            row = data[close[0]]
            print("first <.03 l", int(close[0]), "mask contrast",
                  np.hypot(*row[9:])/row[8])
    if mode == 3:
        print("largest odd deviation", max(abs(complex(*r[6:8])+1-r[3]) for r in data))


if __name__ == "__main__":
    main, controls = [], []
    for mode, radius in [(0, 12), (0, 24)]+[(k, 24) for k in (1, 2, 3, 4)]:
        low, drift1 = simulate(mode, radius, 1)
        high, drift2 = simulate(mode, radius, 2)
        change = np.max(np.abs(high-low))
        print("mode", mode, radius, "balance", drift1, drift2, "change", change, flush=True)
        assert max(change, drift1, drift2) < 1e-5
        describe(mode, radius, high)
        dest = main if not mode else controls
        for l, observation in enumerate(high):
            dest.append((mode, radius, l, *np.rint(observation*1e7).astype(int)))
    for name, rows in (("tests.csv", main), ("controls.csv", controls)):
        with (HERE/name).open("w", newline="") as handle:
            out = csv.writer(handle, lineterminator="\n")
            out.writerow(COLS)
            out.writerows(rows)
        print(name, len(rows))
