"""Bounds and sampled tests for oriented velocity pulses. Use python run.py 147."""
from fractions import Fraction as Q
from itertools import product
from math import ceil, factorial
from pathlib import Path
import csv

import numpy as np


HERE = Path(__file__).resolve().parent
GAMMA = 160
LENGTH = 216


def save(label, header, rows):
    with (HERE/(label+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            writer.writerow(row)


def bounds():
    # Each row is a strict comparison, with explicit slack between stages.
    k, l, a = Q(22, 7), LENGTH, Q("1.01")
    duration = Q(".076")
    slope = Q(140, 64)
    yield "exp", 100000, sum(Q(12**i, factorial(i)) for i in range(31))
    yield "first", 2*k/96*slope, Q(".144")
    yield "second", (2*k*slope/96)**2+2*k*420/(16*96**2), Q(".04")
    factor = Q(140**2*factorial(6)**2, factorial(13))
    yield "spatial", (2*k)**2/96*factor, Q(".672")
    yield "force_inside_squared", Q(4, 27), Q(".39")**2
    yield "force_outside", Q("1.1")*(Q("1.1")**2-1), Q(".39")
    yield "G", l*Q(".43")**2*duration/(4*GAMMA), Q(".0048")
    yield "velocity_squared", 2*Q(".0048")/Q(".36"), Q(".164")**2
    yield "error_norm", duration*Q(".164"), Q(".013")
    yield "sup_squared", Q(".013")**2/l+2*Q(".013")*Q(".164"), Q(".066")**2
    yield "ball", a+Q(".066"), Q("1.1")
    yield "reference", a-1+(1+a)*(Q(1, 32)**2+Q(1, 100000)), Q(".012")
    yield "terminal_norm_squared", l*Q(".012")**2, (Q(".19")-Q(".013"))**2
    yield "reference_kinetic", Q(l, 2)*GAMMA**2*(1+a)**2*Q(1, 10**10), Q(".0012")
    yield "free_squared", Q(".672") + Q(".0012"), Q(".821")**2
    yield "error_squared", Q(".0048"), Q(".07")**2
    yield "terminal", Q(".891")**2+(Q("2.1")*Q(".19")/2)**2, Q(".84")
    yield "chord_displacement", Q(".078")+Q(".144")/8, Q(".2")
    yield "low_radius", Q(".88"), Q(l, 4)*(1-Q(".9")**2)**2
    r, R = Q(".02"), Q(".9")
    yield "radial", Q(".88"), Q("1.4")*(R-R**3/3-r+r**3/3)


def grid():
    d, h, c = Q(1, 2560), Q(1, 8), Q(".8")
    a, J = Q(".35"), Q("1.04")*Q(".84")
    yield "elapsed", Q(12, GAMMA)+2*d, Q(".076")
    yield "coercive", a, 1-c*c-d*d/2
    yield "step_squared", 2*d*c*J/a, Q(".04")**2
    yield "root_squared", c*d*J, Q(".02")**2
    yield "small_term", d*Q(".02")/2+d*d*Q(".04")**2/32, a
    yield "midpoint", J*(1+h*h/6), Q(".88")
    yield "low_anchor", 4*Q(".88")/LENGTH, (Q("1.1")**2-1)**2
    yield "high_anchor", Q(".88"), Q("1.4")*(Q(8, 3)-2-Q("1.1")**3/3+Q("1.1"))
    S, D, M, lam = 2, Q(".04"), Q("2.02"), Q("1.4")
    yield "lambda", lam, 4*(1-c*c)+d*d*(1-3*M*M)
    yield "eta", 0, 1-d*d*(M*M-1)/(2*a)
    yield "xi", 1+d*d/(2*a), Q("1.04")*(1-d*d*(M*M-1)/(2*a))
    yield "dissipation", 8*d*S*D/lam**2, GAMMA


def settings():
    for q in (8, 16):
        for gap in (0, 8, 16, 24):
            for x, y in product((-1, 0, 1), repeat=2):
                yield q, gap, x, y, Q(1, 16)
        for step in ("1", "1.4", "1.417", "1.418", "1.45", "1.75", "2"):
            yield q, 8, 1, 1, Q(step)


def winding(u):
    return round(np.angle(np.roll(u, -1)*u.conj()).sum()/(2*np.pi))


def min_chord(u):
    edge = np.roll(u, -1)-u
    # In a near-constant region a nonzero edge can have squared length
    # rounding to zero. Project onto a unit tangent in length units.
    length = np.hypot(edge.real, edge.imag)
    tangent = np.zeros_like(edge)
    np.divide(edge.real, length, out=tangent.real, where=length > 0)
    np.divide(edge.imag, length, out=tangent.imag, where=length > 0)
    offset = (-(u.conj()*tangent).real).clip(0, length)
    minimum = np.min(abs(u+tangent*offset))
    if not np.isfinite(minimum):
        raise ArithmeticError("Nonfinite minimum chord radius")
    return minimum


def trial(q, gap, x, y, step):
    tau = Q(12, GAMMA)
    dt = step/GAMMA
    n = ceil(tau/dt)+1
    d, g = float(dt), float(step/2)
    size = LENGTH*q
    s = (np.arange(96*q)+.5)/(96*q)
    phase = s**4*(35+s*(-84+s*(70-20*s)))
    T = np.ones(size, complex)
    for start, sign in ((0, x), ((96+gap)*q, y)):
        T[start:start+96*q] = np.exp(2j*np.pi*sign*phase)
    speed = GAMMA*(T-1.01)
    u = np.ones_like(T)
    old = u-d*(1+g)*speed
    for tick in range(n):
        lap = np.roll(u, 1)+np.roll(u, -1)-2*u
        nxt = (2*u-(1-g)*old+(d*q)**2*lap+d*d*(1-abs(u)**2)*u)/(1+g)
        u, old = nxt, u
    v = (u-old)/d
    grad = q*(np.roll(u, -1)-u)
    oldgrad = q*(np.roll(old, -1)-old)
    H = (.5*abs(v)**2+.5*(grad.conj()*oldgrad).real+.25*(1-abs(u)**2)*(1-abs(old)**2)).sum()/q
    minimum = min_chord(u)
    coefficient = (1-g*g)*(1-((1-g)/(1+g))**n)
    error = np.max(abs(u-(1+coefficient*(T-1.01))))
    return (q, gap, x, y, step, n, winding(np.ones_like(T)), winding(speed), winding(u),
            *(format(a, ".14g") for a in (speed.imag.sum()/q, minimum, H, error)))


if __name__ == "__main__":
    save("bounds", "test left right", bounds())
    save("grid", "test left right", grid())
    save("trials", "q gap first second gamma_d n w_initial w_velocity winding charge min_chord H max_error",
         (trial(*params) for params in settings()))
