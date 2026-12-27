"""307. Independent replay in the original variables with Fourier derivatives and RK4."""
import argparse
import csv
from math import cos, exp, pi, sin
from pathlib import Path

import numpy as np


def rows(name, header):
    with Path(__file__).with_name(name).open(newline="") as f:
        data = csv.reader(f)
        assert next(data) == header.split()
        yield from data


def replay(n, moving):
    # Solve the wave and both real comparison equations in a single RK step.
    size = 36
    phase = (2*pi/size)*np.arange(size)
    carrier = np.cos(phase)+1j*np.sin(phase)
    lap = -(n/4)**2 * np.minimum(np.arange(size), size-np.arange(size))**2
    y = np.zeros((2, size+2), complex)
    y[0] = 0.5
    y[0, :size] += carrier
    if moving:
        y[1, :size] = (-1+1j*n)*carrier/4
    steps = 128*n
    dt = 2*pi/steps

    def rhs(t, state):
        u, v = state
        a = (1-u.real**2-u.imag**2)*u-v/2
        a[:size] += np.fft.ifft(lap*np.fft.fft(u[:size]))
        a[-2] -= (1+moving)*exp(-t/2)*u[-2]
        return np.array([v, a])

    samples = {}
    for j in range(steps):
        t = j*dt
        k1 = rhs(t, y)
        k2 = rhs(t+dt/2, y+dt*k1/2)
        k3 = rhs(t+dt/2, y+dt*k2/2)
        k4 = rhs(t+dt, y+dt*k3)
        y += (dt/6)*(k1+2*k2+2*k3+k4)
        if (j+1) in (steps//4, steps//2, steps):
            t = (j+1)*dt
            f = y[0, :size]
            mean, free = y[0, -2:]
            z = exp(-t/4)*complex(cos(n*t/4), sin(n*t/4) if moving else 0)
            def power(g):
                return np.vdot(g, g).real/size
            predicted = abs(mean)**2+abs(z)**2
            samples[2*(j+1)/steps] = (power(f), predicted, power(f-z*carrier-mean)**0.5,
                                       power(f-z*carrier-free)**0.5)
    return samples, abs(y[0, -2])**2+exp(-pi)/2


def check(details):
    wave = rows("waves.csv", "sites launch n time_pi brightness prediction rms_error uncoupled_error")
    control = rows("controls.csv", "launch n energy_density angular_current worst_error margin")
    failures, unresolved = [], []
    largest = 0

    def decide(name, gap):
        if abs(gap) <= 0.0002:
            unresolved.append(name)
        elif gap < 0:
            failures.append(name)

    for n in (15, 16, 31, 32, 63, 64, 127, 128):
        for moving, launch in enumerate(("standing", "traveling")):
            tag = f"{launch}-{n}"
            exact, cutoff = replay(n, moving)
            for sites in (24, 48):
                saved = {}
                for time in (0.5, 1, 2):
                    row = next(wave)
                    assert row[:3] == [str(sites), launch, str(n)] and float(row[3]) == time
                    value = np.array(row[4:], dtype=float)
                    delta = np.max(np.abs(value-exact[time]))
                    assert delta <= 0.0002, (tag, sites, time, delta)
                    largest = max(largest, delta)
                    saved[time] = value
            row = next(control)
            assert row[:2] == [launch, str(n)]
            energy, current, worst, margin = map(float, row[2:])
            assert abs(energy-((1+moving)*n*n+moving)/32-9/64) < 1e-8
            assert abs(current-3*n/2) < 1e-8
            assert abs(worst-max(a[2] for a in saved.values())) < 1e-10
            assert abs(margin-(saved[2][0]-cutoff)) < 1e-8
            assert abs(margin-(exact[2][0]-cutoff)) < 0.0002
            if n >= 31:
                decide(tag+"-field", 4/n-worst)
                decide(tag+"-coupling", saved[2][3]-saved[2][2])
                decide(tag+"-sign", (1 if moving or n % 2 == 0 else -1)*margin-0.005)
            if details:
                print(tag, "worst", worst, "uncoupled at end", saved[2][3], "margin", margin)
    assert next(wave, None) is None and next(control, None) is None
    print("307 checked 96 fields. Largest grid discrepancy", largest,
          "misses", failures, "unresolved", unresolved)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
