"""307. Nonlinear damped ring in a repeating cell, using split wave propagation."""
import csv
from functools import cache
from math import exp, pi
from pathlib import Path

import numpy as np


@cache
def slow(c):
    steps = 4096
    h = 2*pi/steps
    u, v = 0.5, 0.0
    samples = {}

    def slope(t, a, b):
        return b, (1-a*a-c*exp(-t/2))*a-b/2

    for j in range(steps):
        t = h*j
        a, b = slope(t, u, v)
        d, e = slope(t+h/2, u+a*h/2, v+b*h/2)
        f, g = slope(t+h/2, u+d*h/2, v+e*h/2)
        l, m = slope(t+h, u+f*h, v+g*h)
        u += (a+2*d+2*f+l)*h/6
        v += (b+2*e+2*g+m)*h/6
        if j+1 in (steps//4, steps//2, steps):
            samples[2*(j+1)/steps] = u
    return samples


def simulate(n, c, sites, per_turn):
    # One cell has angle psi=nx/4. Integrate y=exp(t/4)u and p=y_t.
    carrier = np.exp((2j*pi/sites)*np.arange(sites))
    y = 0.5+carrier
    velocity = (c-1)*(-0.25+0.25j*n)*carrier
    p = velocity + 0.25*y
    modes = np.fft.fftfreq(sites, 1/sites)
    derivative = np.fft.ifft(1j*n*modes*np.fft.fft(y))
    current = (np.conj(y[0])*derivative[0]).imag
    energy = np.mean((np.abs(velocity)**2+np.abs(derivative/4)**2)/2
                     + (1-np.abs(y)**2)**2/4)
    steps = n*per_turn
    h = 2*pi/steps
    a = 1/(2-2**(1/3))
    w = modes*n/4
    stages = []
    for dt in (a*h, (1-2*a)*h, a*h):
        stages.append((dt, np.cos(w*dt), dt*np.sinc(w*dt/pi), -w*np.sin(w*dt)))
    samples = []
    for j in range(steps):
        t = j*h
        for dt, cosine, sine_over_w, minus_w_sine in stages:
            p += (dt/2)*y*(17/16-exp(-t/2)*np.abs(y)**2)
            f, g = np.fft.fft(y), np.fft.fft(p)
            y = np.fft.ifft(cosine*f + sine_over_w*g)
            p = np.fft.ifft(cosine*g + minus_w_sine*f)
            t += dt
            p += (dt/2)*y*(17/16-exp(-t/2)*np.abs(y)**2)
        if j+1 in (steps//4, steps//2, steps):
            time_pi = 2*(j+1)/steps
            t = pi*time_pi
            field = exp(-t/4)*y
            fast = exp(-t/4)*carrier*(np.cos(n*t/4) if c == 1 else np.exp(1j*n*t/4))
            forecast = slow(c)[time_pi] + fast
            control = slow(0)[time_pi] + fast
            brightness = np.mean(np.abs(field)**2)
            samples.append((sites, "standing" if c == 1 else "traveling", n, time_pi,
                            brightness, np.mean(np.abs(forecast)**2),
                            np.sqrt(np.mean(np.abs(field-forecast)**2)),
                            np.sqrt(np.mean(np.abs(field-control)**2))))
    return samples, energy, current


def save(name, header, rows):
    with Path(__file__).with_name(name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            writer.writerow(format(x, ".15g") if isinstance(x, (float, np.floating))
                            else x for x in row)


def run():
    waves, controls = [], []
    for n in (15, 16, 31, 32, 63, 64, 127, 128):
        for c in (1, 2):
            for sites, per_turn in ((24, 32), (48, 64)):
                samples, energy, current = simulate(n, c, sites, per_turn)
                waves.extend(samples)
                assert abs(energy-((2*n*n+9) if c == 1 else (4*n*n+11))/64) < 1e-8
                assert abs(current-1.5*n) < 1e-8
            margin = samples[-1][4]-slow(c)[2]**2-exp(-pi)/2
            controls.append((samples[0][1], n, energy, current, max(x[-2] for x in samples), margin))
    save("waves.csv", "sites launch n time_pi brightness prediction rms_error uncoupled_error", waves)
    save("controls.csv", "launch n energy_density angular_current worst_error margin", controls)
    print("307 launches", len(controls), "sampled fields", len(waves))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
