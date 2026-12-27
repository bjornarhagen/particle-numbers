"""Gauss steps on a local frame and a separate exponential scalar solution."""

import argparse
import csv
from cmath import exp as cexp
from math import ceil, cos, exp, floor, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
COUNTS = (64, 256, 1024, 4096)


def reference(T, ell):
    omega = .4*ell
    lam = sqrt(1.0625-omega**2)

    def terms(mu, time, start):
        # start=0 for homogeneous series. start=1 for unit forcing.
        z, c = mu, 1
        value, slope = 0., 0.
        for j in range(45):
            if j:
                z -= .5
                c = (1 if j == start else -c)/(z*z-lam*lam)
            if j >= start:
                p = c*cexp(z*time)
                value += p.real
                slope += (z*p).real
        return value, slope

    def basis(time):
        return (terms(lam, time, 0), terms(-lam, time, 0),
                terms(1j*omega, time, 1))

    (a, b), (c, d), (p, v) = basis(0.)
    det = a*d-b*c
    assert abs(det+2*lam) < 1e-11
    grow, decay, forced = [y+lam*x for x, y in basis(T)]
    output = []
    for rho in (.25, 0.):
        position, velocity = 1-rho*p, -1-rho*v
        left = (position*d-c*velocity)/det
        right = (a*velocity-b*position)/det
        output.append(exp(-lam*T)*(left*grow+right*decay+rho*forced))
    return output


def integrate(T, ell, n, level):
    # In the variations use real for the changed launch and imaginary for full.
    lam2 = 1.0625-(.4*ell)**2
    om = sqrt((.4*n)**2-1.0625)
    nu = sqrt((.4*(2*n-ell))**2-1.0625)
    steps = level*ceil(30*T*.4*n/pi)
    h = T/steps
    g = sqrt(3)/6
    h1, h2 = h*(.5-g), h*(.5+g)

    def factors(w):
        # Position and velocity divided by w rotate without damping.
        # Only off-diagonal stages affect the two positions.
        z = h*sin(2*g*h*w)/w
        return (cos(h*w), sin(h*w), cos(h1*w), sin(h1*w),
                cos(h2*w), sin(h2*w), -(.25-g)*z, (.25+g)*z, h/(2*w))

    cy, sy, cy1, sy1, cy2, sy2, y12, y21, gy = factors(om)
    cb, sb, cb1, sb1, cb2, sb2, b12, b21, gb = factors(nu)
    y, v = 1., -1/om
    b, z = -1j, 1j/nu
    a, u = 1+1j, -1-1j
    # The low component evolves in physical time. Its stage positions
    # use the square of the two-stage Gauss coefficient matrix.
    main, a12, a21 = h*h/24, h*h*(.25-g)/2, h*h*(.25+g)/2
    end1, end2 = h*h*(.5+g)/2, h*h*(.5-g)/2
    for j in range(steps):
        c1 = -exp(-.5*(j*h+h1))
        c2 = -exp(-.5*(j*h+h2))
        f1, f2 = cy1*y+sy1*v, cy2*y+sy2*v
        d1, d2 = cb1*b+sb1*z, cb2*b+sb2*z
        e1, e2 = a+h1*u, a+h2*u
        y1, y2, b1, b2, a1, a2 = f1, f2, d1, d2, e1, e2
        for _ in range(4):
            t1 = c1*y1*y1
            t2 = c2*y2*y2
            fy1, fy2 = t1*y1, t2*y2
            fb1, fb2 = t1*(2*b1+a1), t2*(2*b2+a2)
            fa1 = lam2*a1+t1*(2*a1+b1)
            fa2 = lam2*a2+t2*(2*a2+b2)
            y1, y2 = f1+y12*fy2, f2+y21*fy1
            b1, b2 = d1+b12*fb2, d2+b21*fb1
            a1, a2 = e1+main*fa1+a12*fa2, e2+a21*fa1+main*fa2
        y, v = (cy*y+sy*v+gy*(sy2*fy1+sy1*fy2),
                cy*v-sy*y+gy*(cy2*fy1+cy1*fy2))
        b, z = (cb*b+sb*z+gb*(sb2*fb1+sb1*fb2),
                cb*z-sb*b+gb*(cb2*fb1+cb1*fb2))
        a, u = a+h*u+end1*fa1+end2*fa2, u+h*(fa1+fa2)/2
    lam = sqrt(lam2)
    result = exp(-lam*T)*(u+lam*a)
    return result.imag, result.real


def replay(verbose):
    rows = [[], []]
    maximum = [{n: 0. for n in COUNTS} for _ in rows]
    change = 0.
    rounding = 1.
    for T in (2, 6):
        for ell in range(-2, 3, 2):
            values = reference(T, ell)
            for n in COUNTS:
                coarse = integrate(T, ell, n, 1)
                fine = integrate(T, ell, n, 2)
                for j, observed in enumerate(fine):
                    change = max(change, abs(coarse[j]-observed))
                    err = abs(values[j]-observed)
                    maximum[j][n] = max(maximum[j][n], err)
                    if n == 4096:
                        assert err < .001 and abs(observed-values[1-j]) > .01
                    data = (observed, values[j], values[1-j], err)
                    cells = [floor(x*1e6+.5) for x in data]
                    rounding = min(rounding, min(.5-abs(x*1e6-y) for x, y in zip(data, cells)))
                    rows[j].append((T, ell, n, *cells))
                    if verbose:
                        print(T, ell, n, j, *data)
    print("largest change", change, "minimum rounding margin", rounding/1e6)
    assert change < 2e-7
    for group, bounds, filename in zip(rows, maximum, ("tests.csv", "controls.csv")):
        assert 8*bounds[4096] < bounds[64]
        with (ROOT/filename).open(newline="") as handle:
            reader = csv.reader(handle)
            assert next(reader) == "T l n finite scalar other error".split()
            saved = [tuple(map(int, row)) for row in reader]
        assert len(group) == len(saved) == 24
        for actual, expected in zip(saved, group):
            assert actual == expected, (actual, expected)
        print(filename, len(group), "maximum errors", bounds)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    replay(parser.parse_args().details)
