"""578. Check launch, radii, time panels, independent FD solution and geometry."""

import argparse
import csv
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import comb, factorial, hypot, isqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def load(name, path):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


driver = load("exclusion", HERE/"exclusion.py")
core = driver.core
fd_path = HERE/"replay568.py"
if not fd_path.exists():
    fd_path = HERE.parent/"568-shared"/"check.py"
replay = load("replay568", fd_path)
prior = HERE/"shared568.csv"
if not prior.exists():
    prior = HERE.parent/"568-shared"/"tests.csv"


def bounds():
    assert (core.N, core.DEGREE, core.RATE, core.ORDER) == (3073, 12, 64, 11)
    assert core.TUBE <= .00005 and core.UP >= 1.0000001 and core.UNIT > 2**-53
    assert 20*200*F(factorial(15), 2**15*100**14) < F(1, 10**16)
    assert F(16*comb(32, 16), 4**16) == core.J and core.CHARGE > .0055
    assert F(54**2, 30**2)*60 < 200 and F(54**2, 30**2) < 4
    assert hypot(.17*(1+16*.16**2), .17) < 60*.0055
    assert 100*F(5, 2)/(1-F(9, 1024))/(8*512**2) < F(121, 10**6)


def validate_launch(key, sign, state):
    n, shift, pulse, other = key
    x = np.arange(3073)*(96/3073)-2
    x[x >= 48] -= 96
    y, p = replay.base.fd.incident(x, 3, 1/n)
    a, b = replay.base.fd.shape(x+9-shift/8)
    c, d = replay.base.fd.shape(x-9)
    y[0] = np.exp(1j*(pulse*a+sign*other*c)/100)
    p[0] = 1j*y[0]*(sign*other*d-pulse*b)/100
    y[0] -= 1
    for data, array in ((y, state[0]+state[1]), (p, state[2])):
        assert np.max(abs(data-array[::2]-1j*array[1::2])) < 1e-12


def validate(key, sign, rows, details):
    state = driver.launch(key, sign)
    validate_launch(key, sign, state)
    # Reuse the 569 residual functions. Track the components of the
    # error separately and independently step through the readout times.
    parts = np.array([1e-15, 0., 0., 0., 0., 0., 0.])
    old_mass = 1.
    offset, column = (5, 9) if sign == 1 else (7, 10)
    factor, allowance = (60, 10**6) if key[0] == 30 else (200, 4*10**6)
    upper = 0.
    for j in range(1024):
        y, mass, g, defects, sizes = core.slab(state)
        parts *= max(mass/old_mass, 1.)
        old_mass = mass
        parts[2:] += defects/64
        r = g/64
        parts *= core.UP*(1+r+.5*r*r/(1-r/3))
        radius = core.UP*sum(parts)
        assert radius < .00005
        if j >= 896:
            for k in range((j-896)*8, min((j-895)*8, 1025)+int(j == 1023)):
                row = rows[k]
                phase = row[4]/8-j
                assert 0 <= phase <= 1
                obs = np.array(core.detector_read(y, phase))*key[0]**2/900
                distance = hypot(*(obs-np.array(row[offset:offset+2])/10**10))
                assert distance < 2e-10
                local = core.UP*(factor*radius*10**12+allowance)
                assert row[column] > 0 and abs(local-row[column]) < 2
                assert row[offset]*100+row[column] < 25*10**11
                upper = max(upper, local)
        if j != 1023:
            state, jump = core.endpoint(y, state[1], sizes)
            parts[1] += jump

    m = replay.Branch(key, sign, (24, 256))
    largest = 0.
    for k, row in enumerate(rows):
        if k:
            m.step(m.fields, 512)
        same = np.array(row[offset:offset+2])/10**10
        largest = max(largest, hypot(*(m.measure(m.fields)-same)))
    assert max(m.drift, m.charge) < 1e-5 and m.boundary < 1e-7
    assert largest < 1e-6
    if details:
        print(key, sign, "allowance", upper*1e-12, "FD gap", largest,
              "FD energy, Q, edge", m.drift, m.charge, m.boundary, flush=True)


def compare(rows, saved, previous):
    points = [(100*(r[5]-r[7]), 100*(r[6]-r[8])) for r in rows]
    candidates = []
    for (a, b), (c, d) in zip(points[:-1], points[1:], strict=True):
        x, y = c-a, d-b
        k = max(0, min(1, F(-a*x-b*y, x*x+y*y))) if x or y else 0
        candidates.append((a+k*x)**2+(b+k*y)**2)
    minimum = min(candidates)
    floor = isqrt(minimum.numerator//minimum.denominator)
    assert floor**2 <= minimum < (floor+1)**2
    ep, em = (max(row[i] for row in rows) for i in (9, 10))
    cost = ep+em+2*121*10**6
    assert saved[4:] == (floor, ep, em, 242*10**6, floor-cost)
    assert abs(previous[10]*10**5-floor) < 10**6
    # Allow two units for local radius replay, 200 for the local readout,
    # once for each sign. The saved bounds use the generating run itself.
    assert floor > cost+404


def table(file, fields):
    with file.open(newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        assert header == ("den a signal reference "+fields).split()
        rows = [tuple(map(int, row)) for row in reader]
    assert all(len(row) == len(header) for row in rows)
    return rows


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--details", action="store_true")
    details = args.parse_args().details
    bounds()
    trials = table(HERE/"tests.csv", "tick Aplus Bplus Aminus Bminus errorplus errorminus")
    controls = table(HERE/"controls.csv", "distance errorplus errorminus bend lower")
    previous = table(prior, "numA numB qA qB gap qmin dmin loA hiA loB hiB simple")
    assert len(trials) == 6150 and len(replay.SETTINGS) == 6
    for i, (key, result, old) in enumerate(zip(replay.SETTINGS, controls, previous, strict=True)):
        assert result[:4] == old[:4] == key
        group = trials[i*1025:(i+1)*1025]
        assert [r[:5] for r in group] == [(*key, t) for t in range(7168, 8193)]
        compare(group, result, old)
        for sign in (-1, 1):
            validate(key, sign, group, details)
    print("578 verified", len(trials), "paired samples and", len(controls), "exclusions")


if __name__ == "__main__":
    main()
