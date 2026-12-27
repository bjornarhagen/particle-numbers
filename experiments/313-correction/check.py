"""313. Check the slow coefficients numerically and replay with split waves."""
import argparse
import csv
from cmath import exp as cis_exp
from math import cos, exp, hypot, pi, sin
from pathlib import Path

import numpy as np


EPS = 0.000005


def read(name, columns):
    with Path(__file__).with_name(name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == columns.split()
        yield from rows


def slow(moving, end, steps):
    x = np.zeros(7)
    x[0] = 0.5
    dt = end/steps

    def rhs(t, state):
        u, v, a, b, c, y, p = state
        r = exp(-t/4)
        coeff = 1-u*u-(1+moving)*r*r
        force = moving*r*r*(u*a+r*b/4)
        slope = 17/16-2*u*u-(3+moving)*r*r/4
        return np.array([v, coeff*u-v/2, u*u, r*u, slope, p, coeff*y+force-p/2])

    saved = []
    for j in range(steps):
        t = dt*j
        k1 = rhs(t, x)
        k2 = rhs(t+dt/2, x+dt*k1/2)
        k3 = rhs(t+dt/2, x+dt*k2/2)
        k4 = rhs(t+dt, x+dt*k3)
        x += dt*(k1+2*k2+2*k3+k4)/6
        if moving:
            u, v, a, b, _, y, p = x
            torque = exp(-(t+dt)/2)*(a*a/2+b*b/8)
            assert abs(u*p-v*y-torque) < 1e-8
        if j+1 in (steps//4, steps//2, steps):
            saved.append(x.copy())
    return saved


def coefficient_tests(samples):
    data = read("phase.csv", "time quantity lo hi")

    def bounds(t, key, lower, upper):
        row = next(data)
        assert row[:2] == [t, key]
        lo, hi = (int(x)*1e-6 for x in row[2:])
        assert 0 < lower-lo < 2.1e-6 and 0 < hi-upper < 2.1e-6
        return lo, hi

    for name, t, state in zip(("pi/2", "pi", "2pi"), (pi/2, pi, 2*pi), samples):
        _, _, a, b, c, y, _ = state
        r = exp(-t/4)
        mean = 4*y
        main = 2*r*abs(c)
        rms = hypot(mean, main, 2*r*a, r*b)
        mean_range = bounds(name, "mean", mean, mean)
        main_range = bounds(name, "original", main, main)
        rms_range = bounds(name, "rms", rms, rms)
    u, _, a, b, _, y, _ = slow(True, 16, 8192)[-1]
    angle = 4*y/u
    # Integrate h's majorant as a quadratic with exponential weight.
    r = exp(-4)
    extra = 16*r*r*(a*a + 4*a*2.25 + 8*2.25**2 + (abs(b)+6*r)**2/4)
    angle_range = bounds("infinity", "angle", angle, angle+extra)
    assert next(data, None) is None
    return mean_range, main_range, rms_range, angle_range


def replay(n, moving, samples):
    count = 24
    carrier = np.exp(2j*pi*np.arange(count)/count)
    z = 0.5+carrier
    p = z/4+moving*carrier*(1j*n-1)/4
    w = n*np.fft.fftfreq(count, 1/count)/4
    steps = 32*n
    h = 2*pi/steps
    a = 1/(2-2**(1/3))
    stages = []
    for dt in (a*h, (1-2*a)*h, a*h):
        stages.append((dt, np.cos(w*dt), dt*np.sinc(w*dt/pi), -w*np.sin(w*dt)))
    samples = iter(samples)
    for j in range(steps):
        t = j*h
        for dt, C, S, R in stages:
            p += (dt/2)*z*(17/16-exp(-t/2)*abs(z)**2)
            f, g = np.fft.fft(z), np.fft.fft(p)
            z = np.fft.ifft(C*f+S*g)
            p = np.fft.ifft(R*f+C*g)
            t += dt
            p += (dt/2)*z*(17/16-exp(-t/2)*abs(z)**2)
        if j+1 not in (steps//4, steps//2, steps):
            continue
        time = 2*(j+1)/steps
        u, _, a, b, c, y, _ = next(samples)
        t = time*pi
        r, tau = exp(-t/4), n*t/4
        phase = cis_exp(1j*tau)
        # Form all residuals in Fourier coefficients. Mean is mode zero.
        delta = np.fft.fft(z)*r/count
        delta[0] -= u
        mean = delta[0]
        delta[1] -= r*(phase if moving else phase.real)
        old = np.linalg.norm(delta)
        if moving:
            delta[1] += 2j*r*c*phase/n
        else:
            delta[1] -= r*(1+2*c)*phase.imag/n
        primary = np.linalg.norm(delta)
        delta[0] -= 4j*y/n
        if moving:
            delta[-1] += 2j*r*a/phase/n
            delta[2] -= 1j*r*b*phase**2/n
        else:
            delta[-1] += 2*r*a*phase.imag/n
            delta[2] += r*b*phase.imag*phase.real/n
        yield time, (old, primary, np.linalg.norm(delta), mean.real, mean.imag, 0, 4*y/n)


def check(details):
    slow_states = [slow(m, 2*pi, 4096) for m in (False, True)]
    m, p, k, angle = coefficient_tests(slow_states[1])
    misses, unresolved = [], []

    def decide(tag, distance, tol=0):
        if abs(distance) <= tol:
            unresolved.append(tag)
        elif distance < 0:
            misses.append(tag)

    decide("mean", m[0]-5.5)
    decide("primary", 2.5-p[1])
    decide("limit", min(k[0]-6.3, 6.5-k[1]))
    decide("angle", min(angle[0]+25, -4-angle[1]))
    data = read("fields.csv", "launch n time_pi old original_only corrected real imag pred_real pred_imag")
    largest = 0
    for moving, label in enumerate(("standing", "traveling")):
        for n in (47, 50, 95, 98, 191, 194):
            for time, exact in replay(n, moving, slow_states[moving]):
                tag = f"{label}-{n}-{time}"
                row = next(data)
                assert row[:2] == [label, str(n)] and float(row[2]) == time
                saved = np.array(row[3:], dtype=float)
                assert saved.shape == (7,) and np.all(np.isfinite(saved))
                delta = np.max(np.abs(saved-exact))
                largest = max(largest, delta)
                if delta > EPS:
                    unresolved.append(tag+"-grid")
                    continue
                old, main, fixed, _, imag, _, _ = saved
                decide(tag+"-second", 100/n**2-fixed, EPS)
                if time != 2:
                    continue
                if details:
                    print(tag, "n*raw", n*old, "n²*corrected", n*n*fixed,
                          "n*imag", n*imag)
                if moving:
                    decide(tag+"-K", min(n*old-k[1], k[0]-n*old)+.2, n*EPS)
                    decide(tag+"-primary", main-.8*old, 1.8*EPS)
                    decide(tag+"-full", .25*old-fixed, 1.25*EPS)
                    decide(tag+"-imag", imag, EPS)
                elif n % 2:
                    decide(tag+"-odd", min(old-1.4/n, 2.3/n-old), EPS)
                    decide(tag+"-full", .4*old-fixed, 1.4*EPS)
                else:
                    decide(tag+"-even", min(old-8/n**2, 16/n**2-old), EPS)
    assert next(data, None) is None
    print("313 checked 10 coefficient bounds and 36 fields. Maximum difference", largest,
          "misses", misses, "unresolved", unresolved)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
