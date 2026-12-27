"""Audit the kernel via symmetric powers and replay the velocity updates."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, sqrt
from pathlib import Path
import csv
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("The checks require assertions.")


def read(name):
    with (HERE/(name+".csv")).open() as stream:
        yield from csv.DictReader(stream)


def proof():
    d, h, c = Q(1, 2560), Q(1, 8), Q(4, 5)
    R, s, slope, B = Q(5, 2), Q(201, 100), Q(18, 125), Q(67, 5)
    c0, T = Q(17, 10), Q(19, 100)
    a, D, M, lam = Q(7, 20), Q(12, 5), Q(106, 5), Q(7, 5)
    H = 2900
    J = Q(26, 25)*H
    assert J == 3016 and M == 20+D/2 and Q(7, 5)**2 < 2
    gain = Q(41, 5)
    expected = {
        "gain133": (Q(447, 200)**2/(Q(2, 9)*Q(181, 462)-Q(1, 9)**2), gain**2),
        "speed133": (gain/32, s),
        "slope133": (gain*Q(15, 32)/32, slope),
        "curve133": (gain*Q(15, 16)/32, Q(1, 4)),
        "free_sup": (1+s*s, Q(9, 4)**2),
        "rhs": (R*(R*R-1)+Q(1, 4), B),
        "error": (B*Q(3, 256), R-Q(9, 4)),
        "error_scaled": (Q(648, 32**4)*B*B, Q(167, 500)**2),
        "free_scaled": (108*(slope**2/1024+(s/100000)**2), Q(47, 1000)**2),
        "total": ((Q(47, 1000)+Q(167, 500))**2+54*((R*R-1)/32)**2, c0),
        "anchor": (c0, Q(54*225, 1024)),
        "away": (c0, Q(7, 5)*(Q(21, 16)-Q(3, 256))),
        "effective_ratio": (c**4, 1-(80*d)**2),
        "duration": (Q(3, 16)+2*d, T),
        "grid_error": (B*T/64, R-Q(9, 4)),
        "grid_error_energy": (Q(27, 32)*T*B**2, Q(27, 5)**2),
        "grid_free": (108*(slope**2+(s/625)**2), Q(3, 2)**2),
        "grid_total": ((Q(27, 5)+Q(3, 2))**2+54*(R**2+1)**2, H),
        "coercive": (a, 1-c*c-d*d/2),
        "step": (2*d*c*J/a, D*D),
        "small_root": (c*d*J, 1),
        "small_term": (d*(Q(1, 2)+d*D*D/32), a),
        "midpoint": ((1+h*h/6)*J, 3100),
        "anchor_grid": (Q(3100, 54), 8**2),
        "cap": (3100, Q(7, 5)*(Q(20**3-3**3, 3)-17)),
        "lambda": (lam, 4-4*c**2+(1-3*M**2)*d**2),
        "xi_eta": (1+d*d/(2*a), Q(26, 25)*(1+(1-M**2)*d*d/(2*a))),
        "dissipative": (160*d*D/lam**2, 64),
        "under_amplitude": (M, 64//2)
    }
    count = len(expected)
    for row in read("bounds"):
        x, y = expected.pop(row["test"])
        assert Q(row["left"]) == x < y == Q(row["right"]), row
    assert not expected
    return count


@lru_cache(None)
def squares(n, k):
    # Expand the squared entries of the normalized symmetric tensor power.
    # For k > 8 this is only polynomial continuation, not a squared norm.
    out = [0]*(2*n+1)
    for j in range(n+1):
        for l in range(n+1):
            terms = range(max(0, j+l-n), min(j, l)+1)
            c = {r: (-1)**(l-r)*comb(l, r)*comb(n-l, j-r) for r in terms}
            value = 0
            for r in terms:
                for s in terms:
                    d = j+l-r-s
                    value += c[r]*c[s]*(8-k)**(n-d)*k**d
            weight = Q(comb(n, l)*value, comb(n, j))
            assert weight.denominator == 1
            if k <= 8:
                assert 0 <= weight <= 8**n
            out[n+l-j] += int(weight)
    assert sum(out) == (n+1)*8**n and out == out[::-1]
    return out


def controls(details):
    expected = {(k, n, N) for k in (0, 1, 2, 4, 6, 7, 8, 9)
                for n in range(2 if k == 9 else 19) for N in (0, 5, 9, 27)}
    count = len(expected)
    outcomes = Counter()
    for row in read("controls"):
        k, n, N = map(int, (row["eighths"], row["degree"], row["sites"]))
        expected.remove((k, n, N))
        total = squares(n, k)
        if N:
            total = [sum(total[(n+idx) % N::N]) for idx in range(N)]
        assert total == list(map(int, row["coefficients"].split()))
        assert 8**n == int(row["denominator"]) and min(total) == int(row["minimum"])
        assert (min(total) < 0) == (k > 8 and n == 1)
        outcomes["negative" if min(total) < 0 else "nonnegative"] += 1
    assert not expected
    if details:
        print(outcomes)
    return count


def start(case, sign, gamma, q):
    if sign:
        assert case in ("complex", "pure")
        half = (np.arange(48*q)+.5)/(96*q)
        y = 35*half**4-84*half**5+70*half**6-20*half**7
        z = np.pi*2*y
        wave = np.exp(1j*np.r_[z, -z[::-1]])
        T = np.ones(216*q, complex)
        T[:96*q], T[104*q:200*q] = wave, wave if sign == 1 else wave.conj()
        return gamma*(T-1.01) if case == "complex" else 1j*gamma*T.imag
    points = [0, 7, 10]+([12, 16, 18] if case == "A" else [])
    v = np.zeros((27, 8*q))
    s = (np.arange(4*q)+.5)/(4*q)
    profile = 10*s**3-15*s**4+6*s**5
    v[points] = np.r_[profile, profile[::-1]]
    return 1j*(447/200)*sqrt(6237/466)*(v.ravel()-1/9)


def replay(case, sign, q, r, gamma, n):
    g = gamma/(2*r)
    limit = sqrt(1+2*r*r*(1-sqrt(1-g*g)))
    assert (q/r)**4 <= 1-g*g
    v = start(case, sign, gamma, q)*(1-g)
    u = np.ones_like(v)
    peak = low = 1.
    high = negative = first = winding = 0
    for i in range(1, n+1):
        u = u+v/r
        grad = np.roll(u, -1)-u
        force = u*(1-u.real*u.real-u.imag*u.imag)+q*q*(grad-np.roll(grad, 1))
        v = ((1-g)*v+force/r)/(1+g)
        peak, low = max(peak, abs(u).max()), min(low, u.real.min())
        if not high and peak > limit:
            high = i
        if not negative and low <= 0:
            negative = i
        if (i == n or not first) and low <= 0:
            shifted = np.roll(u, -1)
            det = (u.conj()*shifted).imag
            rise = (u.imag <= 0) & (shifted.imag > 0) & (det > 0)
            fall = (shifted.imag <= 0) & (u.imag > 0) & (det < 0)
            winding = int(rise.sum()-fall.sum())
            if winding and not first:
                first = i
    return limit, peak, low, high, negative, first, winding


def trials(details):
    expected = {(name, sign, 8, 2560, Q(gamma)) for name in ("complex", "pure")
                for sign in (1, -1) for gamma in (64, 160)}
    expected.update((name, 0, 16, 40, Q(gamma)) for name in "AP" for gamma in (".061", ".5", "2", "8", "32"))
    count = len(expected)
    scores = Counter()
    for row in read("trials"):
        case, s, q, r, gamma = row["case"], int(row["sign"]), int(row["q"]), int(row["r"]), Q(row["gamma"])
        expected.remove((case, s, q, r, gamma))
        n = int(row["steps"])
        assert n == (120*r if not s else 1+(12*r+int(gamma)-1)//int(gamma))
        values = replay(case, s, q, r, float(gamma), n)
        for key, val in zip(("threshold", "peak", "min_real"), values[:3]):
            assert abs(float(row[key])-val) < 1e-8
        hi, neg, first, final = values[3:]
        assert (hi, neg, first, final) == tuple(int(row[k]) for k in ("overshoot", "nonpositive", "first", "final"))
        if case == "complex":
            scores["complex", not hi and final == 1+s] += 1
        else:
            assert not neg or 0 < hi < neg
            assert not first or 0 < neg <= first
            if case == "pure":
                assert not hi and not neg
            elif hi and not first:
                scores["overshoot without winding", True] += 1
            if gamma == 32:
                scores["positive at 32", not neg] += 1
            if gamma == Q(".061"):
                scores["final minus one", final == -1] += 1
        if details:
            print(case, s, gamma, "peak, min real, crossing ticks, W", *values[1:])
    assert not expected
    if details:
        print(scores)
    return count


if __name__ == "__main__":
    details = "--details" in sys.argv
    print("151 verified", proof(), "inequalities,", controls(details), "kernels,", trials(details), "histories")
