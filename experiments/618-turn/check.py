"""Independent angular derivative and physical-site rotating integrations."""

import argparse
import csv
import importlib.util
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"check615.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"615-tuning"/"check.py"
SPEC = importlib.util.spec_from_file_location("check615", SOURCE)
TOOLS = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(TOOLS)


def anisotropy():
    # Calculate the torque bracket from a single normalizing exponential.
    def frequency(i):
        return 2*(i[0]-i[1])+i[2]+i[4]-i[3]-i[5]
    original = TOOLS.energy_polynomial()
    generator = {}
    for n in range(3, 7):
        current = TOOLS.change(original, generator, 1)
        for i, x in current.items():
            if sum(i) == n and frequency(i):
                generator[i] = x/frequency(i)
    normal = TOOLS.change(original, generator, 1)
    assert all(not frequency(i) for i in normal)
    angular = {(0, 0, 0, 1, 1, 0): 1, (0, 0, 1, 0, 0, 1): -1}
    torque = TOOLS.bracket(angular, normal)
    assert all(sum(i) == 6 and i[0] == i[1] == 0 for i in torque)
    # Twice the torque for real W,P is -36B W^5P+360B W^3P^3-324B WP^5.
    coefficients = [sum(x for i, x in torque.items() if i[4]+i[5] == k)
                    for k in range(7)]
    b = -coefficients[1]/36
    assert coefficients == [0, -36*b, 0, 360*b, 0, -324*b, 0]
    print("Independent anisotropy", b, flush=True)
    return -4*float(b)/(5*math.sqrt(3/8))


def force(m, r, p, a):
    # Return the full nonlinear force after removing the exact linear part.
    left = m+p+r
    right = m+p-r
    blank = m-2*p
    qsum = left+right+blank
    qsq = left**2+right**2+blank**2

    def site(q):
        return -q*(q+qsum)-(1+a*q)*(q*q+qsq)/2

    x, y, z = site(left), site(right), site(blank)
    return np.array([(x+y+z)/3, (x-y)/2, (x+y-2*z)/6])


def history(keys):
    n, d, c = np.array(keys).T
    a = 1/(4*np.pi*n)
    b = 292727/1105920
    y = np.array([a*(-5/32+a*a*(b+a*d)), np.ones_like(a), -1j*c*a**4])
    initial = TOOLS.energy(y, a)
    rules = list(TOOLS.quadrature(44))
    path = [y]
    worst = 0.
    for lap in range(1, 120*int(max(n))+1):
        for phase, real, imag in rules:
            base = y[:, None, :]
            previous = base
            for _ in range(42):
                f = force(*(previous*phase).real, a)
                updated = base+a*((real@f)+1j*(imag@f))
                if np.max(abs(updated-previous)) < 2e-15:
                    break
                previous = updated
            else:
                raise AssertionError(("iteration", lap))
            y = np.where(lap <= 120*n, updated[:, -1], y)
        path.append(y)
        worst = max(worst, float(np.max(abs(TOOLS.energy(y, a)/initial-1))))
    assert worst < 1e-8
    return np.array(path), worst


def measure(n, d, c, path, seed):
    gamma = math.sqrt(3/8)
    z, w, p = path[:120*n+1].T

    def crossing(f):
        if f[n] >= 0:
            return .5
        for i in range(n, len(f)-1):
            if f[i] < 0 <= f[i+1]:
                return (i-f[i]/(f[i+1]-f[i]))/(2*n)
        return -1.

    def interpolate(f, tau):
        x = tau*2*n
        j = math.floor(x)
        if j == x:
            return f[j]
        return f[j]+(x-j)*(f[j+1]-f[j])

    center = crossing(-2*z.imag)
    reading = crossing(2*(p.imag-z.imag))
    odd = gamma*d
    even = seed-c/2
    size = math.hypot(odd, math.sqrt(3)*even)
    target = error = -1
    if size:
        target = math.log(2*(4*math.pi*n)**4/size)/gamma
        error = max(abs(interpolate(z, target)), abs(interpolate(w, target)-1j*odd/size),
                    abs(interpolate(p, target)-1j*even/size))
    iw = interpolate(w, center).imag if center > 0 else 0.
    ip = interpolate(p, center).imag if center > 0 else 0.
    return target, center, reading, iw, ip, error


def rows(name):
    with (ROOT/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == "N code prediction mean receiver W P error".split()
        values = [tuple(map(int, row)) for row in reader]
    assert len(values) == 15 and all(len(row) == 8 for row in values)
    return values


def verify(details):
    seed = anisotropy()
    keys = [(n, j) for n in (2, 4, 8, 16, 32) for j in range(3)]
    data = rows("tests.csv")+rows("controls.csv")
    assert [row[:2] for row in data] == 2*keys
    cases = [(n, math.sqrt(8)*seed if j == 2 else 0., 4*seed if j == 1 else 0.)
             for n, j in keys]
    for n in (2, 4, 8, 16, 32):
        shift = math.ldexp((4*math.pi*n)**5, -47)
        cases.extend([(n, 0., 2*seed), (n, -shift, 0.), (n, shift, 0.)])
    path, drift = history(cases)
    gaps = []
    for j, (key, row) in enumerate(zip(cases, data, strict=True)):
        expected = measure(*key, path[:, :, j], seed)
        discrepancy = max(abs(x-y/10**7) for x, y in zip(expected, row[2:], strict=True))
        gaps.append((discrepancy, j))
        if details or discrepancy > .02:
            print(j, row[:2], "gap", discrepancy, "calculated", *expected, flush=True)
    print("Relative drift", drift, "max gap", max(gaps))
    assert all(g < (.02 if data[j][0] < 32 else .1) for g, j in gaps)
    print("618 verified angular coefficients, 15 tests and 15 precision controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
