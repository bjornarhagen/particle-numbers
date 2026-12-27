"""Explore harmonic mixing on the planar ring of experiment 01."""
import csv
from math import ceil, log, pi, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).parent
LENGTH = 48*pi
GAMMA = 1.
OMEGA = .75
TIMES = (0, 5, 15, 30, 45, 60, 75)
LEVEL = .1
KEY = "n m q sites amplitude control"
SUMMARY = ("dt residual rate leading_time balance added first_mixing linear_5 "
           "measured_time final_turns final_min final_max_angle")
SPECTRA = ("time h0 h1 h2 h3 h4 uniform off_max dominant turns "
           "min_amplitude max_angle charge")


def cases():
    for n in range(120, 151):
        for q in (2, 3, 4):
            m = (n+(q-1)//2)//q  # Nearest integer to n/q, rounding ties down.
            for a in (.2, .1):
                yield n, m, q, 48*m, a, "pair"
            if n in (125, 137, 149):
                for label in ("low", "high", "third"):
                    yield n, m, q, 48*m, .2, label
            if n == 137:
                yield n, m, q, 48*m+1, .2, "pair"
                for label in ("pair", "low", "high", "third"):
                    yield n, m, q, 96*m, .2, label
    yield 137, 69, 2, 48*69, .2, "pair"


def exponent(k, sites, dt):
    """Growing root of the linear, damped difference equation at zero."""
    h = LENGTH/sites
    b = 2+dt**2*(1-(2*np.sin(pi*k/sites)/h)**2)
    d = GAMMA*dt/2
    return log((b+sqrt(b*b-4*(1-d*d)))/(2*(1+d)))/dt


def predict(n, m, q, sites, amplitude, dt):
    """Keep only the first nonzero power of launch amplitude in each mode.

    The coefficient array has a separate linear uniform response at 0.
    Pairs (2s-1, 2s) carry frequencies n-sm and n+(s-1)m, starting at s=1.
    """
    s = np.arange(1, q+1)
    modes = np.r_[0, np.column_stack((n-s*m, n+(s-1)*m)).ravel()]
    linear = dt**2*(1-(2*sites*np.sin(pi*modes/sites)/LENGTH)**2)
    cur = np.zeros(len(modes), complex)
    cur[:3] = [1., .5, 1.]
    old = cur

    # In the leading cubic source for order s, i+j+k=s+1. The two
    # unconjugated factors come from one side and the conjugate from the other.
    triples = []
    for s in range(2, q+1):
        for side in (0, 1):
            for i in range(1, s):
                for j in range(1, s+1-i):
                    k = s+1-i-j
                    triples.append((2*s-1+side, 2*i-1+side, 2*j-side, 2*k-1+side))
    target, left, middle, right = np.array(triples).T
    d = GAMMA*dt/2
    factor = amplitude**(2*q-1)
    for step in range(round(TIMES[-1]/dt)):
        force = linear*cur
        np.add.at(force, target, -dt**2*cur[left]*cur[middle].conj()*cur[right])
        if step == 0:
            new = cur*(1+1j*OMEGA*dt*(1-d))+.5*force
        else:
            new = (2*cur-(1-d)*old+force)/(1+d)
        if factor*abs(new[-2]) >= LEVEL:
            frac = log(LEVEL/(factor*abs(cur[-2])))/log(abs(new[-2])/abs(cur[-2]))
            response = abs(cur[0])*(abs(new[0])/abs(cur[0]))**frac
            return (step+frac)*dt, LEVEL/response
        old, cur = cur, new
    raise ArithmeticError("No predicted crossing")


def wave(k, sites):
    # Reduce the phase before evaluating the exponential. A tiny stray low
    # harmonic matters when the first allowed one is seventh order.
    return np.exp((2j*pi/sites)*((np.arange(sites)*k) % sites))


def trial(key):
    """Advance a full periodic field. The evolution has no Fourier filter."""
    n, m, q, sites, amplitude, control = key
    h = LENGTH/sites
    stride = ceil(2/h)
    dt = 1/stride
    rate = exponent(n-q*m, sites, dt)
    leading, balance = predict(n, m, q, sites, amplitude, dt)
    cur = amplitude*(wave(n, sites)+.5*wave(n-m, sites))
    added = 0.
    if control == "third":
        added = 1.e-5*amplitude
        cur += added*wave(2*(n-m), sites)
    elif control in ("low", "high"):
        added = (.95 if control == "low" else 1.05)*balance
        cur += added

    d = GAMMA*dt/2
    velocity = 1j*OMEGA*cur
    c = (dt/h)**2

    def force(u, cubic=True):
        f = c*(np.roll(u, -1)-2*u+np.roll(u, 1))
        return f+dt**2*(1-abs(u)**2)*u if cubic else f+dt**2*u

    old = cur-dt*(1+d)*velocity+.5*force(cur)
    # Identical initial data for the linear control, with its own acceleration.
    prev, lin = cur, cur+dt*(1-d)*velocity+.5*force(cur, False)
    for _ in range(1, 5*stride):
        prev, lin = lin, (2*lin-(1-d)*prev+force(lin, False))/(1+d)
    residual = n-q*m
    detector = wave(-residual, sites)/sites
    linear_5 = abs(detector@lin)

    indices = np.rint(sites*np.fft.fftfreq(sites)).astype(int)
    outside = (indices-n) % m != 0
    measured = None
    last = abs(detector@cur)
    rows = []
    for step in range(TIMES[-1]*stride+1):
        if step % stride == 0 and step//stride in TIMES:
            spectrum = abs(np.fft.fft(cur))/sites
            peak = indices[spectrum.argmax()]
            angles = np.angle(np.roll(cur, -1)*cur.conj())
            turns = np.sum(angles)/(2*pi)
            minimum = abs(cur).min()
            max_angle = abs(angles).max()
            charge = h*np.sum((old.conj()*cur).imag)/dt
            family = [spectrum[(n-j*m) % sites] for j in range(5)]
            rows.append((*key, step//stride, *family, spectrum[0], spectrum[outside].max(),
                         peak, turns, minimum, max_angle, charge))
        if step == TIMES[-1]*stride:
            break
        old, cur = cur, (2*cur-(1-d)*old+force(cur))/(1+d)
        if step == 0:
            mixing = abs(np.fft.fft(cur)[(n-2*m) % sites])/sites
        if measured is None:
            value = abs(detector@cur)
            if value >= LEVEL:
                measured = (step+log(LEVEL/last)/log(value/last))*dt
            last = value
    return (*key, dt, residual, rate, leading, balance, added, mixing, linear_5,
            measured, turns, minimum, max_angle), rows


def main():
    def clean(row):
        return [x if isinstance(x, str) or x is None else f"{x:.14g}" for x in row]

    with (HERE/"counts.csv").open("w", newline="") as a, \
         (HERE/"spectra.csv").open("w", newline="") as b:
        counts, spectra = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        counts.writerow((KEY+" "+SUMMARY).split())
        spectra.writerow((KEY+" "+SPECTRA).split())
        for key in cases():
            summary, rows = trial(key)
            counts.writerow(clean(summary))
            spectra.writerows(clean(row) for row in rows)


if __name__ == "__main__":
    main()
