"""Test launch and target curves by adaptive argument increments."""

import csv
from cmath import exp, phase
from fractions import Fraction as Q
from math import cos, pi, sin, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TIMES = [(1, 12), (1, 9), (1, 4), (1, 2), (3, 4), (50001, 100000), (11, 12), (0, 0)]


def winding(f, derivative, floor):
    def piece(l, r, fl, fr):
        mid = (l+r)/2
        fm = f(mid)
        assert abs(fm) > floor and r-l > 1e-13
        if abs(fm) > floor+derivative*(r-l)/2+1e-11:
            return phase(fr/fl)
        return piece(l, mid, fl, fm)+piece(mid, r, fm, fr)

    w = piece(0, tau, f(0), f(tau))/tau
    assert abs(round(w)-w) < 1e-9
    return round(w)


def test(t, k, sign, fix):
    eta = abs(sin(t))/(400*k)
    e = fix/4
    derivative = k*(1+eta)+e

    def read(wait, floor):
        def curve(x):
            side = cos(k*x)+1j*sign*eta*sin(k*x)
            return .5+side*exp(1j*k*k*(t-wait))+e*cos(x)*exp(1j*(t-wait))
        return winding(curve, derivative, floor)

    initial = read(0, eta if fix or abs(sin(k*k*t)) >= abs(sin(t))/(100*k) else 0)
    final = read(t, eta/4)
    assert final == sign*k
    return initial, final


def cubic():
    # Cubic coefficient 1/500, time upper bound 22/14 + 1/32.
    start = Q(401, 100)
    end = Q(11, 7)+Q(1, 32)
    bound = Q(17, 4)
    assert bound**2*(1-2*end*start**2/500) > start**2
    assert (bound-4)+Q(6, 32) < Q(12, 25)
    assert Q(12, 25)**2 < Q(15, 64)


def run():
    cubic()
    with (ROOT/"tests.csv").open("w", newline="") as f, (ROOT/"controls.csv").open("w", newline="") as g:
        main, extra = [csv.writer(file, lineterminator="\n") for file in (f, g)]
        main.writerow("p q target repair launch later".split())
        extra.writerow("p q k sign fixed before after".split())
        for p, q in TIMES:
            t = pi*p/q if q else pi*(sqrt(2)-1)
            for target in range(-8, 9):
                k = abs(target)
                if k:
                    fix = int(abs(sin(k*k*t)) < abs(sin(t))/(100*k))
                    pair = test(t, k, target//k, fix)
                else:
                    fix = 0
                    pair = (winding(lambda x: 1, 0, 0),)*2
                assert pair == (0, target)
                main.writerow([p, q, target, fix, *pair])
            for k in range(1, 9):
                if not q or k*k*p % q:
                    continue
                for sign in (-1, 1):
                    for fix in (0, 1):
                        pair = test(t, k, sign, fix)
                        assert pair == (0 if fix else k*sign, k*sign)
                        extra.writerow([p, q, k, sign, fix, *pair])
    print("677 checked all angular segments, resonance controls and cubic budget")


if __name__ == "__main__":
    run()
