"""Product rule replay, exact margins and independent finite differences."""

import argparse
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
SPEC = spec_from_file_location("slope", ROOT/"slope.py")
driver = module_from_spec(SPEC)
old = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    SPEC.loader.exec_module(driver)
finally:
    sys.dont_write_bytecode = old
path = ROOT/"replay585.py"
replay = driver.r.m.load("replay", path if path.exists() else ROOT.parent/"585-reversal"/"check.py")
fd = replay.fd
U = 10**12


def read(path, header, length):
    with path.open(newline="") as f:
        raw = csv.reader(f)
        assert next(raw) == header.split()
        rows = [tuple(map(int, row)) for row in raw]
    assert len(rows) == length and all(len(row) == len(header.split()) for row in rows)
    return rows


def constants():
    replay.constants()
    assert (driver.FIRST, driver.LAST, driver.r.FIRST, driver.r.m.N) == (960, 1000, 920, 3073)
    assert 1+48*.11**2 > .13*2*1.125+1.125**2
    assert (.4**.5+.001+768e-8) < .64
    lv, lw = 12*.11**2*.64, 4*.11**2*.35
    assert (lv/1.125)**2+lw**2 < .085**2
    assert 2*(lv+768*lw)*1.001e-8+1e-9 < 3.5e-7
    assert .11**2*.35**2*3072*10000*1.2e-16 < 1e-10
    h = 1/65536
    assert (.64*h)**2/96+1.28*.64*h < .004**2
    assert .12*.64 < .077 and .24*.64 < .154
    assert .07*10*(.12**2+2.01*1.00001/2) < .72
    assert .077+.72*h*h < .08 and .154+.72*h < .16
    assert .64*(2*1.00001**2-1+16*.12**2) < .8
    assert 2*(.12**2*.4+.154*.12*.64+.12**2*.64*.8) < .052
    assert .154/(1-7*h) < .155 and .155*.24 < .038
    assert 1.00001*.038+.07*.154*h+.315*(.12**2+(3*1.00001**2-1)/2) < .36
    assert .154+.36*h < .16 and .154**2 < .024 and .052+.077*.36 < .08
    assert 2*(.16**2+.052)+2.01*.08*1.00001*.315/2 < .22
    assert .315*.08*.12**2/2+.035*h*2*.08*.16 < .001
    assert .16*.154+.08+.16**2+.052+.038*.077+.001 < .22
    assert .077*.72 < .056
    assert .16**2+2*(.012+.026+.056)/3+(2.01*.08)**2/8 < .1
    assert .16+.035*h*.08 < .161 and (.161*.154+.052)/4 < .025


def probe(y, poly, phase):
    # 4 * (y dot y) * (y dot y_t), without differentiating the scalar quartic.
    size = np.zeros((25, 3073))
    rate = np.zeros((24, 3073))
    velocity = 64*np.arange(1, 13)[:, None, None]*y[1:]
    for k, field in enumerate(y):
        size[k:k+13] += np.einsum("is,jis->js", field, y)
        rate[k:k+12] += np.einsum("is,jis->js", field, velocity)
    gram = size@rate.T
    ref = (384/3073)*np.array([np.trace(gram[:, ::-1], 23-i) for i in range(48)])
    err = np.sum(abs(ref-poly))
    probe.maximum = max(err, probe.maximum)
    assert err < 1e-12
    for z in (0., phase, .5, 1.):
        f = np.polynomial.polynomial.polyval(z, y)
        w = np.polynomial.polynomial.polyval(z, velocity)
        value = (384/3073)*np.sum(np.sum(f*f, axis=0)*np.sum(f*w, axis=0))
        assert abs(value-np.polynomial.polynomial.polyval(z, poly)) < 1e-12


def interval_checks(rows, controls):
    pad = (22*U+100*65536-1)//(100*65536)
    for t, (row, test) in enumerate(zip(rows, controls, strict=True), 960):
        k, a, b, c, d = row
        assert k == t and a <= b and c <= d
        g = (c-b)*65536
        assert test == (k, a-pad, b+pad, c-pad, d+pad,
                        a-d-2*pad, b-c+2*pad, (5*g-2*U)//(10*65536),
                        (10*g-3*U)//(60*65536))
    path = ROOT/"limits585.csv"
    if not path.exists():
        path = ROOT.parent/"585-reversal"/"controls.csv"
    history = read(path, "tick plus_low plus_high minus_low minus_high Xgap Egap", 233)
    replay.intervals(history)
    assert min(history[974-920][5:]) > 0 and max(history[977-920][5:]) < 0
    main, extra = rows[14:17], controls[14:17]
    print("X signs and delta prediction", all(b < 0 < c and b-c < -20000000
                                              for _, a, b, c, d in main))
    print("contact signs, decreasing differences, ordered",
          all(r[2] < 0 < r[3] for r in extra), all(r[6] < 0 for r in extra),
          all(min(r[7:]) > 0 for r in extra))


def challenge(sign, samples, controls):
    sim = fd.fd.Flux(24, 512)
    alpha = .7336-.002/32
    y, p = sim.begin((96/11, 0, 100*alpha, 66, 1, sign))
    sim.advance(y, p, 2, Q(919, 8))
    y[0] -= 1
    y[1] *= sim.b
    p[1] *= sim.b
    for _ in range(7):
        fd.rk4(sim, y, p, 2, 1/512)
    fd.rk4(sim, y, p, 2, 6/16384)
    y[0] = p[0] = 0
    fd.rk4(sim, y, p, 0, 26/16384)
    for _ in range(40*8+4):
        fd.rk4(sim, y, p, 0, 1/512)
    h, step = 1/65536, 1/8192

    def contact(offset):
        z, w = y.copy(), p.copy()
        if offset:
            fd.rk4(sim, z, w, 0, offset)
        x = np.sum(abs(z[1])**4)/sim.cells
        fd.rk4(sim, z, w, 2, h)
        return np.array([x, *fd.receiver(sim, z, w, h)])

    j = 1 if sign > 0 else 3
    nearest, errors = 1., np.zeros(5)
    for row, ctrl in zip(samples, controls, strict=True):
        if row[0] > 960:
            for _ in range(8):
                fd.rk4(sim, y, p, 0, 1/512)
        slope = 4*np.sum(abs(y[1])**2*(y[1].conj()*p[1]).real)/sim.cells
        x, z, w = contact(0)
        xp, zp, wp = (contact(step)-contact(-step))/(2*step)
        nearest = min(nearest, min(slope, xp)-row[j]/U, row[j+1]/U-max(slope, xp),
                      min(zp, wp)-ctrl[j]/U, ctrl[j+1]/U-max(zp, wp))
        errors = np.maximum(errors, np.abs([xp-slope, (zp-slope)/h, (wp-slope)/h,
                                           (z-x-h*slope/2)/h**2, (w-z-h*slope/6)/h**2]))
    print(sign, "nearest independent margin, FD errors", nearest, errors, flush=True)
    assert nearest > 0 and np.all(errors < [1e-9, .22, .22, .10, .025])


def verify(details):
    constants()
    header = "tick plus_low plus_high minus_low minus_high"
    rows = read(ROOT/"tests.csv", header, 40)
    controls = read(ROOT/"controls.csv", header+" delta_low delta_high XE EY", 40)
    interval_checks(rows, controls)
    for sign in (1, -1):
        challenge(sign, rows, controls)
    probe.maximum = 0.
    expected = driver.tables(*(driver.trace(s, details, probe) for s in (1, -1)))
    print("max polynomial L1 discrepancy", probe.maximum, flush=True)
    for table, alt in zip((rows, controls), expected, strict=True):
        largest = np.max(abs(np.subtract(table, alt)), axis=0)
        print("maximum last-place changes", largest, flush=True)
        assert largest[0] == 0 and max(largest[1:5]) <= 2 and max(largest) <= 4
    print("589 verified", len(rows), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
