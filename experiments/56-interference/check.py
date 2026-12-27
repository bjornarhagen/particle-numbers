"""Replay the stored observations and test the independent weak-field prediction."""
from collections import defaultdict
import csv
from math import comb, isfinite, pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
GRIDS = (1/8, 1/16, 1/32, 1/64)
AMPS = (.025, .05, .10, .20, .40, .80)
CASES = (("linear", 1.), ("single", .80), *(("pair", a) for a in AMPS))
TIMES = (12, 24)
KEY = "h dt kind amplitude time"
HISTORY = "displacement speed field_error velocity_error radial kinetic gradient potential"
PROFILE = "x re im velocity_re velocity_im"


def read(name, fields):
    with (HERE/name).open() as file:
        rows = csv.reader(file)
        assert next(rows) == (KEY+" "+fields).split()
        for h, dt, kind, amp, t, *values in rows:
            assert float(dt) == float(h)/2
            data = tuple(map(float, values))
            assert len(data) == len(fields.split()) and all(map(isfinite, data))
            yield (float(h), kind, float(amp), float(t)), data


def pulse(x):
    c = np.where(abs(x) < 6, (1+np.cos(pi*x/6))/2, 0.)
    return c**4, -pi/3*c**3*np.sin(pi*x/6)


def reference(x, t, kind, a):
    left, dl = pulse(x+12-t)
    right, dr = pulse(x-12+t) if kind != "single" else (0, 0)
    phase = a*(left-right)
    velocity = -1j*a*(dl+dr)
    if kind == "linear":
        return 1j*phase, velocity
    u = np.cos(phase)+1j*np.sin(phase)
    return u-1, velocity*u


def scales(kind, a):
    """Integrate the two squared initial phase profiles analytically."""
    area = 12*comb(16, 8)/4**8
    slope = (2*pi/3)**2*(12*comb(14, 7)/4**7-area)
    return a*np.sqrt((1 if kind == "single" else 2)*np.array([area, slope]))


def replay(h, kind, a, history, profiles):
    """Evolve u−1 by a three-layer recurrence. Recover velocity by differencing."""
    dt = h/2
    n = round(72/h)
    x = h*np.arange(-n, n+1)
    assert 18/h+24/dt+1 < n
    sample = slice(n-round(20/h), n+round(20/h)+1, round(.125/h))
    u, velocity = reference(x, 0, kind, a)

    def increment(z):
        lap = (np.roll(z, 1)-2*z+np.roll(z, -1))/4
        if kind != "linear":
            lap -= dt**2*(2*z.real+abs(z)**2)*(1+z)
        return lap

    def norm(z):
        return sqrt(h*np.sum(abs(z)**2))

    old = u-dt*velocity+.5*increment(u)
    measurements = []
    for i in range(round(24/dt)+1):
        new = 2*u-old+increment(u)
        if i % round(.5/dt) == 0:
            t = i*dt
            key = (h, kind, a, t)
            v = (new-old)/(2*dt)
            ref, speed = reference(x, t, kind, a)
            potential = 0. if kind == "linear" else .25*norm(2*u.real+abs(u)**2)**2
            expected = (norm(u), norm(v), norm(u-ref), norm(v-speed), norm(abs(1+u)-1),
                        .5*norm(v)**2, .5*norm(np.diff(u)/h)**2, potential)
            row = history.pop(key)
            np.testing.assert_allclose(row, expected, rtol=1e-10, atol=1e-11)
            measurements.append(row)
            if t in TIMES:
                saved = profiles[key]
                actual = np.column_stack((x, 1+u.real, u.imag, v.real, v.imag))[sample]
                np.testing.assert_allclose(saved, actual, rtol=0, atol=1e-10)
        old, u = u, new
    return np.asarray(measurements)


def driven(time, refinement):
    """Integrate the retarded oscillator response of each spatial Fourier mode."""
    dx, dt = .125/refinement, .0625/refinement
    # The forcing is confined to |x|+|t−12| <= 6. The response reaches
    # at most |x| = 18 by time 24, inside the half-period of 24.
    x = np.arange(-24., 24., dx)
    times = np.arange(6., min(time, 18.)+dt, dt)
    s = times[:, None]-12
    source = 4*pulse(x-s)[1]*pulse(x+s)[1]
    omega = np.hypot(sqrt(2), 2*pi*np.fft.rfftfreq(len(x), dx))
    kernel = np.sin((time-times[:, None])*omega)/omega
    weights = np.full(len(times), 2.)
    weights[1::2] = 4
    weights[[0, -1]] = 1
    spectrum = (dt/3)*np.sum(np.fft.rfft(source)*kernel*weights[:, None], axis=0)
    return np.fft.irfft(spectrum)[round(4/dx):round(44/dx)+1:refinement]


def check():
    history, profiles = {}, defaultdict(list)
    for key, row in read("history.csv", HISTORY):
        assert key not in history
        history[key] = row
    for key, row in read("summary.csv", PROFILE):
        profiles[key].append(row)
    assert set(profiles) == {(h, k, a, t) for h in GRIDS for k, a in CASES for t in TIMES}
    errors, lengths = {}, {}
    for h in GRIDS:
        for kind, a in CASES:
            rows = replay(h, kind, a, history, profiles)
            energy = rows[:, -3:].sum(axis=1)
            stages = rows[[24, 48]]
            errors[h, kind, a] = stages[:, 2:4]/scales(kind, a)
            if h == GRIDS[-1]:
                assert np.max(abs(energy/energy[0]-1)) < .00005
                if kind == "pair":
                    lengths[a] = stages[:, 4]
                    if a == .025:
                        assert abs(stages[0, 1]/rows[0, 1]-sqrt(2)) < .03
    assert not history
    fine = GRIDS[-1]
    for k, a in CASES[:2]:
        maximum = errors[fine, k, a].max()
        assert maximum < .001 and 3.5 < errors[GRIDS[-2], k, a].max()/maximum < 4.5
    assert errors[fine, "pair", .025].max() < .05
    assert errors[fine, "pair", .80][1].max() > .10
    slopes = np.polyfit(np.log(AMPS[:3]), np.log([lengths[a] for a in AMPS[:3]]), 1)[0]
    assert np.all((1.9 <= slopes) & (slopes <= 2.1))
    for t, slope in zip(TIMES, slopes, strict=True):
        rho = driven(t, 4)
        assert np.linalg.norm(rho-driven(t, 2)) < 1e-6*np.linalg.norm(rho)
        x, re, im, _, _ = np.array(profiles[fine, "pair", .025, t]).T
        assert np.array_equal(x, np.arange(-20., 20.125, .125))
        difference = (np.hypot(re, im)-1)/.025**2-rho
        error = np.linalg.norm(difference)/np.linalg.norm(rho)
        assert error < .02
        print(f"56   Replayed t={t} profiles, radial power {slope:.5f}, prediction error {error:.4%}")


if __name__ == "__main__":
    check()
