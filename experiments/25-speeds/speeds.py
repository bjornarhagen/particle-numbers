"""Wave packets and growing modes in uniform sections of the model of 04."""
import csv
from math import acosh, asin, asinh, ceil, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
G = 4.5
LENGTH, WIDTH, END = 512, 30, 160
GRIDS = ((.25, .1), (.25, .05), (.125, .05))
PACKETS = (("angle", 0., 16), ("angle", 0., 64),
           ("mass", 0., 64), ("mass", 0., 128),
           ("sound", .5, 16), ("sound", .9, 16),
           ("sound", .9, 64), ("sound", 1.1, 16))
P_FIELDS = ("kind w mode h dt epsilon length width time k phase group grid_phase grid_group "
            "first_zero last_zero periods measured_phase center measured_group q_error")
M_FIELDS = ("kind w length h dt epsilon seed mode k growth grid_growth "
            "gain60 gain90 gain120 smooth40 smooth70 smooth100 rate q_error")


def background(kind, w):
    """A constant u and v rotating at fixed amplitude."""
    if kind == "sound":
        return 0., sqrt((G-1+w*w)/16)
    if kind == "mixed":
        b2 = (1-w*w)/(G*G-16)
        return sqrt(1-G*b2), sqrt(b2)
    if kind in ("angle", "mass"):
        return 1., 0.
    raise ValueError(kind)


def rotation(w, dt):
    theta = 2*asin(w*dt/2)
    return theta, cos(theta), w*sqrt(1-(w*dt/2)**2)


def coefficients(k, w, b, h, dt):
    """Squared grid wave number and coefficients of the v dispersion polynomial."""
    _, c, omega = rotation(w, dt)
    p = (2*sin(k*h/2)/h)**2 if h else k*k
    a = c*(2*p+32*b*b)+4*omega*omega
    return p, c, a, p*(p+32*b*b)


def velocities(kind, w, k, h=0., dt=0.):
    """Phase and group velocity at one positive carrier wave number."""
    _, b = background(kind, w)
    p, c, a, constant = coefficients(k, w, b, h, dt)
    if kind == "sound":
        # Smaller root of s² − a s + constant = 0. Evaluate without cancellation.
        s = 2*constant/(a+sqrt(a*a-4*constant))
        slope = (2*p+32*b*b-2*c*s)/(a-2*s)
    elif kind in ("angle", "mass"):
        s, slope = p+int(kind == "mass"), 1.
    else:
        raise ValueError("Choose an oscillating packet branch")
    frequency = 2*asin(dt*sqrt(s)/2)/dt if dt else sqrt(s)
    group = slope*(sin(k*h)/h if h else k)/sqrt(s*(1-dt*dt*s/4))
    return frequency/k, group


def growth(kind, w, k, h=0., dt=0.):
    """Largest positive real growth rate for a rotating background."""
    assert kind in ("mixed", "sound")
    u, b = background(kind, w)
    p, c, a, constant = coefficients(k, w, b, h, dt)
    if kind == "mixed":
        poly = np.polymul([-1, p+2*u*u], [1, -a, constant])
        poly[-2:] -= (2*G*u*b)**2*np.array([-c, p])
    else:
        poly = [1, -a, constant]
    roots = np.roots(poly)
    assert np.max(abs(roots.imag)) < 1e-9
    value = sqrt(max(0., -roots.real.min()))
    return 2*asinh(dt*value/2)/dt if dt else value


def peak_wavelength(w):
    """Maximum of the growing continuum branch at fixed w."""
    u, b = background("mixed", w)
    a, c, d = 2*u*u, 32*b*b, (2*G*u*b)**2
    # Parameterize by r = k² + growth². The derivative of growth² decreases.
    assert 0 < d/a-c < 4*w*w
    low, high = 0., sqrt(d)
    for _ in range(60):
        r = (low+high)/2
        if d*a/(r+a)**2 > 2*r+c:
            low = r
        else:
            high = r
    squared = (d*r/(r+a)-r*(r+c))/(4*w*w)
    return 2*pi/sqrt(r-squared)


def force(f, h):
    """Full nonlinear acceleration in the fixed laboratory axes."""
    u, v = f
    a = (np.roll(f, 1, axis=1)+np.roll(f, -1, axis=1)-2*f)/(h*h)
    deficit, power = 1-abs(u)**2, abs(v)**2
    a[0] += (deficit-G*power)*u
    a[1] += (G*deficit-1-16*power)*v
    return a


def evolution(kind, w, profile, h, dt, end, sample):
    """Release a disturbance at rest relative to its rotating background."""
    u, b = background(kind, w)
    theta, _, omega = rotation(w, dt)
    f = np.empty((2, len(profile)), dtype=complex)
    f[0] = np.exp(1j*profile) if kind == "angle" else u
    f[1] = profile if kind == "mass" else b*np.exp(1j*profile)
    prev = f+(.5*dt*dt)*force(f, h)
    prev[1] -= (1j*dt*omega)*f[1]
    interval, steps = round(sample/dt), round(end/dt)
    assert abs(dt*interval-sample) < 1e-12 and abs(dt*steps-end) < 1e-12
    q0 = omega*b*b*len(profile)*h
    for n in range(steps+1):
        if n % interval == 0:
            charge = np.sum((prev[1].conj()*f[1]).imag)*h/dt
            if kind == "angle":
                value = f[0].imag
            elif kind == "mass":
                value = f[1].real
            else:
                value = (np.exp(-1j*n*theta)*f[1]).imag/b
            yield n*dt, value, abs(charge-q0)
        if n < steps:
            prev, f = f, 2*f-prev+(dt*dt)*force(f, h)


def packet(kind, w, mode, h, dt, epsilon):
    n = round(LENGTH/h)
    x = h*(np.arange(n)-n//2)
    k = 2*pi*mode/LENGTH
    carrier = np.cos(k*x)
    profile = epsilon*carrier*np.exp(-.5*(x/WIDTH)**2)
    crossings, prior = [], 0.
    largest = 0.
    for t, value, error in evolution(kind, w, profile, h, dt, END, .1):
        largest = max(error, largest)
        moment = np.sum(value*carrier)
        if prior > 0 >= moment:
            crossings.append(t-.1*moment/(moment-prior))
        prior = moment
    assert t == END and len(crossings) > 1
    first, last, periods = crossings[0], crossings[-1], len(crossings)-1
    phase = 2*pi*periods/(last-first)/k
    # Positive spatial frequencies give a smooth envelope for each packet.
    spectrum = np.fft.fft(value)
    spectrum[:1] = 0
    spectrum[n//2:] = 0
    power = abs(np.fft.ifft(spectrum))**2
    center = np.sum(abs(x)*power)/np.sum(power)
    return (kind, w, mode, h, dt, epsilon, LENGTH, WIDTH, t, k, *velocities(kind, w, k),
            *velocities(kind, w, k, h, dt), first, last, periods, phase, center,
            center/t, largest)


def mode_run(kind, w, length, h, dt, epsilon, seed):
    n = round(length/h)
    assert n*h == length
    modes = np.arange(1, ceil(.6*length/(2*pi))+1)
    k = 2*pi*modes/length
    phases = np.random.default_rng(seed).uniform(0, 2*pi, size=len(k))
    spectrum = np.zeros(n//2+1, dtype=complex)
    spectrum[modes] = np.exp(1j*phases)
    profile = (epsilon*n/2)*np.fft.irfft(spectrum, n=n)
    # Subtract opposite releases to cancel terms even in the perturbation.
    pairs = [evolution(kind, w, sign*profile, h, dt, 120, .5) for sign in (1, -1)]
    largest, readings = 0., {}
    for (t, a, ea), (s, b, eb) in zip(*pairs, strict=True):
        assert s == t
        largest = max(largest, ea, eb)
        readings[t] = np.fft.rfft(a-b)[modes]/(epsilon*n*spectrum[modes])
    np.testing.assert_allclose(readings[0], 1., atol=1e-9)
    # Use identical smoothing windows. A sum of growing and decaying
    # exponentials still obeys the same three-point relation after filtering.
    offsets = np.arange(-20, 20.25, .5)
    weights = np.exp(-.5*(offsets/4)**2)
    weights /= weights.sum()
    smoothed = [sum(q*readings[t+offset].real for offset, q in zip(offsets, weights))
                for t in (40, 70, 100)]
    for i, number in enumerate(modes):
        gains = [abs(readings[t][i]) for t in (60, 90, 120)]
        a, b, c = [r[i] for r in smoothed]
        rate = ""
        if 1 < a < b < c and c > 10 and a+c > 2*b:
            rate = acosh((a+c)/(2*b))/30
        yield (kind, w, length, h, dt, epsilon, seed, number, k[i],
               growth(kind, w, k[i]), growth(kind, w, k[i], h, dt),
               *gains, a, b, c, rate, largest)


def write(name, fields, rows):
    with (HERE/name).open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(fields.split())
        for row in rows:
            writer.writerow(v if isinstance(v, str) else f"{v:.13g}" for v in row)


def packet_rows():
    for h, dt in GRIDS:
        for kind, w, mode in PACKETS:
            yield packet(kind, w, mode, h, dt, 1e-5)
    for kind, w, mode in (("mass", 0., 64), ("sound", .9, 16)):
        yield packet(kind, w, mode, .125, .05, 1e-6)
        yield packet(kind, w, mode, .0625, .025, 1e-5)


def mode_rows():
    for length in (128, 144, 256):
        for h, dt in GRIDS:
            for kind in ("mixed", "sound"):
                yield from mode_run(kind, .9, length, h, dt, 1e-8, 25)
        yield from mode_run("mixed", .9, length, .125, .05, 1e-9, 42)
    # These lengths are designed to give the indicated counts. Each launch
    # includes every harmonic through k = 0.6, all with the same amplitude.
    wavelength = peak_wavelength(.9)
    for target in (136, 137, 138):
        length = round(4*target*wavelength)/4
        yield from mode_run("mixed", .9, length, .25, .1, 1e-8, 25)
        yield from mode_run("mixed", .9, length, .125, .05, 1e-9, 42)
        if target == 137:
            for w in (.89, .895, .905, .91):
                yield from mode_run("mixed", w, length, .25, .1, 1e-8, 25)
    # Straddle the minimum periodic length for a nonzero growing mode.
    for length in (14.25, 14.5, 15):
        for h, dt in ((.25, .1), (.125, .05)):
            yield from mode_run("mixed", .9, length, h, dt, 1e-8, 25)


if __name__ == "__main__":
    write("packets.csv", P_FIELDS, packet_rows())
    write("modes.csv", M_FIELDS, mode_rows())
