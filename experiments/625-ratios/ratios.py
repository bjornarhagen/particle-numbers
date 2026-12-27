"""Enclose linear returns by lag and compare designs at equal nominal energy."""

import csv
import importlib.util
from fractions import Fraction
from math import isqrt, pi, remainder, sin, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"calibration622.py"
if not PATH.exists():
    PATH = ROOT.parent/"622-calibration"/"calibration.py"
SPEC = importlib.util.spec_from_file_location("calibration622", PATH)
CAL = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CAL)
UNIT = 10**28
STEP = UNIT//10**15


def ratios():
    # Each row is a closed interval in units of 10^-28 turns per peak.
    square = UNIT*UNIT
    for x in (isqrt(5*square//2), (UNIT+isqrt(5*square))//2,
              isqrt(2*square), isqrt(3*square)):
        yield x, x+1

    def atan(n, count):
        return sum(Fraction((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(count))

    lo = (8*atan(5, 26)-2*atan(239, 27))*UNIT
    hi = (8*atan(5, 27)-2*atan(239, 26))*UNIT
    assert lo//1 == hi//1
    yield lo//1, hi//1+1
    for num, den in ((829, 512), (809, 512), (13, 8)):
        exact = num*UNIT//den
        assert exact*den == num*UNIT
        yield exact, exact


def linear(code, bounds):
    low, high = bounds
    gap0 = gap1 = UNIT
    for d in range(1, 65536):
        p = (d*low+UNIT//2)//UNIT
        lo, hi = d*low-p*UNIT, d*high-p*UNIT
        assert max(abs(lo), abs(hi)) <= UNIT//2
        lower, upper = max(0, lo, -hi), max(hi, -lo)
        if upper < gap0:
            lag, closest, gap0, gap1 = d, p, lower, upper
        else:
            assert lower > gap1 or lower == upper == gap0 == gap1
        n = d+1
        if n >= 4 and n & (n-1) == 0:
            left, right = gap0//STEP, -(-gap1//STEP)
            assert 0 <= right-left <= 1
            yield code, n, lag, closest, left, right


def coupling(ratio):
    return (ratio*ratio-1)/(2*ratio*ratio+1)


def amplitude(k):
    lo, hi = 0., .0001
    for _ in range(60):
        a = (lo+hi)/2
        total = a*a*CAL.energy((2., 0., -1., 0.), a, k)
        if total > 9e-8:
            hi = a
        else:
            lo = a
    return a


def nonlinear(code, bounds):
    ratio = sum(bounds)/(2*UNIT)
    nominal = coupling(ratio)
    omega = sqrt(2+2*nominal)
    a = amplitude(nominal)
    assert abs(a*a*CAL.energy((2., 0., -1., 0.), a, nominal)-9e-8) < 1e-20
    for h in (-4, 0, 4):
        k = coupling(ratio+h/1e6)
        energy = a*a*CAL.energy((2., 0., -1., 0.), a, k)
        time, markers, _, drift, _ = CAL.peaks(a, k, omega)
        print("Trajectory", code, h, "drift", drift, "energy", energy, flush=True)
        angles = CAL.phases(markers)
        for m in (0, 8, 32):
            b, c = CAL.fit(angles[:m], ratio) if m else (0., 0.)
            read = CAL.reader(ratio, b, c)
            # Exact ties occur in the nominal 13/8 codebook at every label.
            errors = 512 if code == 7 and not m else CAL.misses(read, angles, m)
            if errors:
                radius = 0.
            elif m:
                _, radius = CAL.radii(angles, ratio, m, False, b, c)
            else:
                radius = min(abs(remainder(angles[n]-pi*(n+j)*ratio, pi))
                             for n in range(512) for j in range(512) if n != j)
            absolute = a*min(map(abs, markers))*sin(radius)
            flags = [int(absolute > noise+5*a*dt) for noise in (1e-9, 1e-7)
                     for dt in (0., 1e-5)]
            print("Reader", m, "misses", errors, "budgets", flags, flush=True)
            yield (code, h, m, round(a*1e12), round(energy*1e15), round(time[-1]*1e6),
                   errors, round(radius*1e12), round(absolute*1e15))


def table(file, header, rule):
    with (ROOT/file).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        for code, bounds in enumerate(ratios()):
            out.writerows(rule(code, bounds))


if __name__ == "__main__":
    table("tests.csv", "id N d p low high", linear)
    table("controls.csv", "id h M amplitude energy time misses angle absolute", nonlinear)
