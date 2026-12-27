"""Rational arithmetic checks and a separate velocity-based grid replay."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, comb
from pathlib import Path
import csv
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("The checker requires assertions.")


def records(name):
    with (HERE/(name+".csv")).open() as stream:
        yield from csv.DictReader(stream)


def compare(file, reference):
    count = len(reference)
    for item in records(file):
        a, b = reference.pop(item["test"])
        assert F(item["left"]) == a < b == F(item["right"]), item
    assert not reference
    return count


def constants():
    # x⁴(1-x)⁴ = (1+x²)P(x)−4, so the integral of P from zero to
    # one exceeds 4 atan(1) = pi. Verify the polynomial identity.
    poly = [4, 0, -4, 0, 5, -4, 1]
    assert [a+b for a, b in zip(poly+[0, 0], [0, 0]+poly)] == [4, 0, 0, 0, 1, -4, 6, -4, 1]
    pi_bound = sum(F(v, j+1) for j, v in enumerate(poly))
    assert pi_bound == F(22, 7) and F(7, 5)**2 < 2
    sigma = term = F(1)
    for k in range(1, 31):
        term *= F(12, k)
        sigma += term
    derivative2 = sum(F(140**2*(-1)**k*comb(6, k), k+7) for k in range(7))
    ang = pi_bound/48
    duration, ball, E, velocity, l2 = F(19, 250), F(11, 10), F(3, 625), F(41, 250), F(13, 1000)
    full, reference, error = F(21, 25), F(3, 250), F(19, 100)
    volume = 216
    dt, h, gamma, c = F(1, 2560), F(1, 8), 160, F(4, 5)
    j, a, r = full*F(26, 25), F(7, 20), F(1, 50)
    A = F(101, 100)
    T = F(21, 20)
    rows = {
        "exp": (10**5, sigma),
        "first": (ang*F(35, 16), F(18, 125)),
        "second": ((ang*F(35, 16))**2+ang*F(105, 4)/96, F(1, 25)),
        "spatial": (96*ang**2*derivative2, F(84, 125)),
        "force_inside_squared": (F(4, 27), F(39, 100)**2),
        "force_outside": (ball**3-ball, F(39, 100)),
        "G": (F(volume, 4*gamma)*duration*F(43, 100)**2, E),
        "velocity_squared": (2*E/(1-c*c), velocity**2),
        "error_norm": (duration*velocity, l2),
        "sup_squared": (l2*(l2/volume+2*velocity), F(33, 500)**2),
        "ball": (A+F(33, 500), ball),
        "reference": (A-1+(A+1)*((dt*gamma/2)**2+F(1, 10**5)), reference),
        "terminal_norm_squared": (volume*reference**2, (error-l2)**2),
        "reference_kinetic": (volume*((A+1)*gamma/10**5)**2/2, F(3, 2500)),
        "free_squared": (F(84, 125)+F(3, 2500), F(821, 1000)**2),
        "error_squared": (E, F(7, 100)**2),
        "terminal": ((F(821, 1000)+F(7, 100))**2+(error*T)**2, full),
        "chord_displacement": (F(33, 500)+reference+h*F(18, 125), F(1, 5)),
        "low_radius": (F(22, 25), volume*F(19, 100)**2/4),
        "radial": (F(22, 25), F(7, 5)*(F(657, 1000)-r+r**3/3))
    }
    assert all(rows[k][0] < rows[k][1] for k in rows)
    M = 2+r
    decision = {
        "elapsed": (F(12, gamma)+2*dt, duration),
        "coercive": (a, 1-c**2-dt**2/2),
        "step_squared": (2*dt*c*j/a, (2*r)**2),
        "root_squared": (dt*c*j, r**2),
        "small_term": (dt*r/2+(dt*r)**2/8, a),
        "midpoint": (j*(1+h**2/6), F(22, 25)),
        "low_anchor": (4*F(22, 25)/volume, (ball**2-1)**2),
        "high_anchor": (F(22, 25), F(7, 5)*(F(2, 3)+ball-ball**3/3)),
        "lambda": (F(7, 5), 4-4*c**2+(1-3*M**2)*dt**2),
        "eta": (0, 1+(1-M**2)*dt**2/(2*a)),
        "xi": (1+dt**2/(2*a), F(26, 25)*(1+(1-M**2)*dt**2/(2*a))),
        "dissipation": (32*dt*r/F(7, 5)**2, gamma)
    }
    return compare("bounds", rows)+compare("grid", decision)


@lru_cache(None)
def packet(q):
    length, n = 96*q, 192*q

    def value(k):
        return k**4*(35*n**3-84*k*n**2+70*k*k*n-20*k**3)

    # Reflection reverses the angular function exactly on these samples.
    assert all(value(k)+value(n-k) == n**7 for k in range(1, n, 2))
    angle = np.pi*2*np.array([value(k)/n**7 for k in range(1, length, 2)])
    wave = np.cos(angle)+1j*np.sin(angle)
    return np.concatenate([wave, wave[::-1].conj()])


def polygon(u):
    # Signed crossings of the positive real ray.
    p = np.roll(u, 1)
    cross = (p.conj()*u).imag
    up = (p.imag <= 0) & (u.imag > 0) & (cross > 0)
    down = (p.imag > 0) & (u.imag <= 0) & (cross < 0)
    w = up.sum()-down.sum()
    # Interior perpendiculars and endpoints.
    edge = u-p
    keep = ((edge.conj()*u).real > 0) & ((edge.conj()*p).real < 0)
    # Form the perpendicular distance with the edge itself. This avoids
    # subtracting nearly equal large products on tiny edges.
    perpendicular = abs((p[keep].conj()*edge[keep]).imag)/abs(edge[keep])
    radius = min(abs(u).min(), perpendicular.min(initial=np.inf))
    assert np.isfinite(radius)
    return int(w), radius


def sample(q, gap, s1, s2, impulse, n):
    one = packet(q)
    wave = {-1: one.conj(), 0: np.ones_like(one), 1: one}
    values = np.r_[wave[s1], np.ones(gap*q), wave[s2], np.ones((24-gap)*q)]
    speed = 160*(values-1.01)
    velocity, radius = polygon(speed)
    assert velocity == 0 and radius >= 1.59
    d, g = float(impulse/160), float(impulse/2)
    u = np.ones_like(values)
    v = (1-g)*speed
    for i in range(n):
        previous = u
        u = previous+d*v
        if i+1 != n:
            r = np.roll(u, -1)-u
            acceleration = (r-np.roll(r, 1))*q*q + (1-u.real**2-u.imag**2)*u
            v = ((1-g)*v+d*acceleration)/(1+g)
    w, radius = polygon(u)
    avg_grad = q*np.diff((previous+u)/2, prepend=(previous[-1]+u[-1])/2)
    vel_grad = q*np.diff(v, prepend=v[-1])
    potential = (1-previous.conj()*u)/2
    H = (np.sum(abs(potential)**2)+(.5-.25*d*d)*np.sum(abs(v)**2)
         +np.sum(abs(avg_grad)**2)/2-d*d*np.sum(abs(vel_grad)**2)/8)/q
    free = np.ones_like(values)
    increment = (1-g)*speed*d
    for _ in range(n):
        free += increment
        increment = increment*(1-g)/(1+g)
    return w, radius, H, np.max(abs(u-free))


def trials(details):
    expected = {(q, g, s, t, F(1, 16)) for q in (8, 16) for g in range(0, 25, 8)
                for s in range(-1, 2) for t in range(-1, 2)}
    expected.update((q, 8, 1, 1, F(k, 1000)) for q in (8, 16)
                    for k in (1000, 1400, 1417, 1418, 1450, 1750, 2000))
    count = len(expected)
    main, control = Counter(), Counter()
    energy, floor, discrepancy, charge = 0., 1., 0., 0.
    for row in records("trials"):
        q, g, s, t, n = (int(row[k]) for k in ("q", "gap", "first", "second", "n"))
        b = F(row["gamma_d"])
        expected.remove((q, g, s, t, b))
        assert n == ceil(12/b)+1
        assert row["w_initial"] == row["w_velocity"] == "0"
        assert np.isfinite(float(row["charge"])), row
        charge = max(charge, abs(float(row["charge"])))
        w, low, H, delta = sample(q, g, s, t, b, n)
        assert w == int(row["winding"]), (row, w)
        for reading, key in ((low, "min_chord"), (H, "H"), (delta, "max_error")):
            assert abs(reading-float(row[key])) < 1e-8, (key, reading, row)
        if b == F(1, 16):
            assert H < .84 and low > .8 and w == s+t and delta < .066
            floor, energy, discrepancy = min(floor, low), max(energy, H), max(discrepancy, delta)
            main[w] += 1
        else:
            target = 2 if 201*b*b < 404 else 0
            control[target == w] += 1
            if details:
                print("control", q, float(b), "expected", target, "observed", w, low, H, delta)
            if b == 2:
                assert w == 0 and low == 1 and H == delta == 0
    assert not expected and charge < 1e-8
    if details:
        print("main", main, "minimum radius", floor, "max H", energy, "max error", discrepancy)
        print("controls", control, "largest residual charge", charge)
    return count


if __name__ == "__main__":
    proof_count = constants()
    runs = trials("--details" in sys.argv)
    print("147 checked", proof_count, "rational bounds and", runs, "finite launches")
