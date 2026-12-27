"""Positive wave kernels and the amplitude needed to escape a half-plane."""
from fractions import Fraction as F
from math import ceil, sqrt
from pathlib import Path
import csv

import numpy as np


HERE = Path(__file__).resolve().parent


def save(name, columns, values):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(values)


def bounds():
    # Strict comparisons in the orders used by the proof.
    S, dx, R, B = F("2.01"), F(".144"), F("2.5"), F("13.4")
    yield "gain133", F("2.235")**2*6237/466, F("8.2")**2
    yield "speed133", F("8.2")/32, S
    yield "slope133", F("8.2")*30/(32*16*4), dx
    yield "curve133", F("8.2")*60/(32*4*16), F(1, 4)
    yield "free_sup", 1+S*S, F("2.25")**2
    yield "rhs", R**3-R+F(1, 4), B
    yield "error", 12*B/32**2, F(".25")
    yield "error_scaled", 216*B**2*3/32**4, F(".334")**2
    yield "free_scaled", 108*((dx/32)**2+S*S/10**10), F(".047")**2
    yield "total", F(".381")**2+54*((R*R-1)/32)**2, F("1.7")
    yield "anchor", F("1.7"), 54*(F(32, 64)-F(1, 32))**2
    yield "away", F("1.7"), F("1.4")*((F(1, 8)-F(1, 512))*32/3-F(3, 8*32))
    d, h, c = F(1, 2560), F(1, 8), F(".8")
    a, D, M = F(".35"), F("2.4"), F("21.2")
    dt, lam, J = F(".19"), F("1.4"), 3016
    yield "effective_ratio", c**4, 1-(160*d/2)**2
    yield "duration", F(12, 64)+2*d, dt
    yield "grid_error", dt*B/64, F(".25")
    yield "grid_error_energy", 216*dt*B*B/(4*64), F("5.4")**2
    yield "grid_free", 108*(dx**2+(160*S)**2/10**10), F("1.5")**2
    yield "grid_total", F("6.9")**2+54*(1+R**2)**2, 2900
    yield "coercive", a, 1-c*c-d*d/2
    yield "step", 2*d*c*J/a, D*D
    yield "small_root", c*d*J, 1
    yield "small_term", d/2+d*d*D*D/32, a
    yield "midpoint", J*(1+h*h/6), 3100
    yield "anchor_grid", F(4*3100, 216), (3**2-1)**2
    yield "cap", 3100, F("1.4")*(F(20**3, 3)-20-9+3)
    yield "lambda", lam, 4*(1-c*c)+d*d*(1-3*M*M)
    yield "xi_eta", 1+d*d/(2*a), F("1.04")*(1-d*d*(M*M-1)/(2*a))
    yield "dissipative", 8*d*20*D/lam**2, 64
    yield "under_amplitude", M, 32


def kernels():
    for k in (0, 1, 2, 4, 6, 7, 8, 9):
        prev = {}
        w = {0: 1}
        for j in range(19 if k <= 8 else 2):
            for n in (0, 5, 9, 27):
                if n:
                    values = [0]*n
                    for i, value in w.items():
                        values[i % n] += value
                else:
                    values = [w[i] for i in range(-j, j+1)]
                yield k, j, n, 8**j, min(values), " ".join(map(str, values))
            new = {}
            for i in range(-j-1, j+2):
                new[i] = ((16-2*k)*w.get(i, 0)+k*(w.get(i+1, 0)+w.get(i-1, 0))
                          -64*prev.get(i, 0))
            prev, w = w, new


def jobs():
    q, r = 8, 2560
    for gamma in (64, 160):
        for orientation in (1, -1):
            p = (np.arange(96*q)+.5)/(96*q)
            angle = 2*np.pi*p**4*(35+p*(-84+p*(70-20*p)))
            T = np.r_[np.exp(1j*angle), np.ones(8*q), np.exp(orientation*1j*angle), np.ones(16*q)]
            duration = ceil(F(12*r, gamma))+1
            for kind in ("complex", "pure"):
                pulse = T-1.01 if kind == "complex" else 1j*T.imag
                yield kind, orientation, q, r, F(gamma), duration, gamma*pulse
    q, r = 16, 40
    for name, marks in (("A", (0, 7, 10, 12, 16, 18)), ("P", (0, 7, 10))):
        j = np.arange(216*q)
        s = (j % (8*q)+.5)/(4*q)
        t = np.minimum(s, 2-s)
        shape = np.isin(j//(8*q), marks)*t**3*(10-15*t+6*t*t)
        speed = 2.235j*(shape-1/9)/sqrt(466/6237)
        for gamma in (F(".061"), F(".5"), F(2), F(8), F(32)):
            yield name, 0, q, r, gamma, 120*r, speed


def trajectory(kind, sign, q, r, gamma, steps, pulse):
    d, g = 1/r, float(gamma/(2*r))
    limit = 1+float(gamma**2)/(2*(1+sqrt(1-g*g)))
    u = np.ones_like(pulse)
    old = u-d*(1+g)*pulse
    high = low = 1.
    first_peak = first_negative = first_turn = 0
    for tick in range(1, steps+1):
        spatial = np.roll(u, -1)+np.roll(u, 1)-2*u
        force = u*(1-abs(u)**2)
        old, u = u, (2*u-(1-g)*old+(q*d)**2*spatial+d*d*force)/(1+g)
        high, low = max(high, abs(u).max()), min(low, u.real.min())
        if not first_peak and high*high > limit:
            first_peak = tick
        if not first_negative and low <= 0:
            first_negative = tick
        if tick == steps or (not first_turn and low <= 0):
            winding = round(np.angle(np.roll(u, -1)*u.conj()).sum()/(2*np.pi))
            if not first_turn and winding:
                first_turn = tick
    return (kind, sign, q, r, gamma, steps, format(sqrt(limit), ".14g"), format(high, ".14g"),
            format(low, ".14g"), first_peak, first_negative, first_turn, winding)


if __name__ == "__main__":
    save("bounds", "test left right", bounds())
    save("controls", "eighths degree sites denominator minimum coefficients", kernels())
    save("trials", "case sign q r gamma steps threshold peak min_real overshoot nonpositive first final",
         (trajectory(*job) for job in jobs()))
