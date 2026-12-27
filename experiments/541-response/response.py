"""Integrate the carrier and two real perturbations in a rotating frame."""

import csv
from math import ceil, cos, exp, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
R = 2.5
TIMES = (2, 6)
MODES = (-2, 0, 2)
COUNTS = (64, 256, 1024, 4096)
COLUMNS = "T l n finite scalar other error".split()


def rk4(f, y, T, steps):
    dt = T/steps
    half = dt/2
    for j in range(steps):
        t = j*dt
        u = f(t, y)
        v = f(t+half, tuple(a+half*b for a, b in zip(y, u)))
        w = f(t+half, tuple(a+half*b for a, b in zip(y, v)))
        z = f((j+1)*dt, tuple(a+dt*b for a, b in zip(y, w)))
        y = tuple(a+dt*(b+2*(c+d)+e)/6 for a, b, c, d, e in zip(y, u, v, w, z))
    return y


def finite(T, ell, n, refine):
    # Real part includes B(0)=-1. Imaginary part starts without B.
    om = sqrt((n/R)**2-17/16)
    nu = sqrt(((2*n-ell)/R)**2-17/16)
    lam = sqrt(17/16-(ell/R)**2)
    start = (1., -1/om, -1., 1/nu, (lam-1)*(1+1j), (lam+1)*(1+1j))

    def derivative(t, state):
        a, b, c, d, p, q = state
        cy, sy, cb, sb = cos(om*t), sin(om*t), cos(nu*t), sin(nu*t)
        h = exp(lam*t)
        y, low, high = a*cy+b*sy, (h*p+q/h)/(2*lam), c*cb+d*sb
        coupling = exp(-t/2)*y*y
        fu = coupling*y/om
        fv = coupling*(low+2*high)/nu
        fw = coupling*(2*low+high)
        return fu*sy, -fu*cy, fv*sb, -fv*cb, -fw/h, fw*h

    steps = refine*ceil(24*om*T/pi)
    return rk4(derivative, start, T, steps)[4]


def scalar(T, ell, refine):
    omega = ell/R
    lam = sqrt(17/16-omega**2)

    def derivative(t, state):
        y, v = state
        return v, lam**2*y-exp(-t/2)*(y-.25*cos(omega*t))

    w, v = rk4(derivative, (1+1j, -1-1j), T, refine*256*T)
    return exp(-lam*T)*(v+lam*w)


def components(z):
    return z.real, z.imag


def simulate():
    rows = [[], []]
    errors = [{n: [] for n in COUNTS} for _ in rows]
    changes = []
    for T in TIMES:
        for ell in MODES:
            theory = scalar(T, ell, 2)
            changes.extend(map(abs, components(theory-scalar(T, ell, 1))))
            for n in COUNTS:
                low = finite(T, ell, n, 1)
                high = finite(T, ell, n, 2)
                changes.extend(map(abs, components(high-low)))
                for index, value in enumerate(components(high)):
                    expected = components(theory)[index]
                    other = components(theory)[1-index]
                    error = abs(value-expected)
                    errors[index][n].append(error)
                    vals = value, expected, other, error
                    rows[index].append((T, ell, n, *(round(w*10**6) for w in vals)))
                    if n == 4096:
                        assert error < .001 and abs(value-other) > .01
    print("largest response change", max(changes))
    assert max(changes) < 2e-7
    return rows, errors


if __name__ == "__main__":
    data, groups = simulate()
    for name, items, diffs in zip(("tests.csv", "controls.csv"), data, groups):
        print(name, len(items), "maximum errors", {n: max(v) for n, v in diffs.items()})
        assert 8*max(diffs[4096]) < max(diffs[64])
        with (ROOT/name).open("w", newline="") as handle:
            out = csv.writer(handle, lineterminator="\n")
            out.writerow(COLUMNS)
            out.writerows(items)
