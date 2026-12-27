"""536. Bound peak heights, then compare with the 533 Runge-Kutta trajectories."""
import csv
import sys
from decimal import Decimal as D, getcontext
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from math import floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
getcontext().prec = 82


def load_solver():
    source = HERE.parent/"533-swings"/"swings.py"
    if not source.is_file():
        source = HERE/"source533.py"
    spec = spec_from_file_location("swings533", source)
    assert spec is not None and spec.loader is not None
    solver = module_from_spec(spec)
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(solver)
    finally:
        sys.dont_write_bytecode = previous
    return solver


wave = load_solver()


def arc(d):
    return sum(D((-1)**i)/((2*i+1)*d**(2*i+1)) for i in range(64))


PI = 16*arc(5)-4*arc(239)
C = PI*5/4
F = (-C/2).exp()
TEN = D(".10")
PAD = D("1e-42")
CAPS = (100000, 67000)


def margins():
    n = D(60000)
    u = 1/D(20000)
    a = D("1.001")
    assert D(".14") < F < D(".141")
    assert D("3.926") < C < D("3.927")
    assert 1+D("1.5")*u*u < a*a and a**4 < D("1.5")
    assert 1+2*a**3 < D("3.01")
    assert 4*a**3*D("3.01")+D("1.5")*u*a**4 < D("12.1")
    assert D("24.2") + D(9)/32 < 25
    assert 2+26*u < D("2.1")
    assert D("1.05")/(1-D("1.05")*u*u) < D("1.1")
    assert 13+2*u < 14 and D("6.25")+3*u < 7
    assert 14+8+2*u < 30 and D("2.25")+30*u < 4
    # q = (2.5/n)/sqrt(1-425/(64n²)).
    g = 1/(1-D(425)/(64*n*n)).sqrt()
    assert g < 1+4/n**2
    assert 25*g*g < 26 and D("2.5")*g/n < u
    assert 4*C < 26 and 26/n.sqrt() < 1
    eps = 1/(n*n.sqrt())
    assert (-C*D(".586")).exp()-26/n**2-eps > TEN
    assert (-C*D(".587")).exp()+26/n**2+eps < TEN
    assert (-C*D(".588")).exp() > D(".099")
    assert D(".099")*C-52/n > 2/n.sqrt()
    assert D(".099")*C/2-26/n > 1/n.sqrt()
    assert D(".04")+2*eps < TEN and D(".15")**2+eps < D(".04")
    for count, d in ((60000, 2), (100000, 1), (67000, D("1.5"))):
        N = D(count)
        z = C*d
        deficit = z-z*z/(2*N)-26/N-1/(D(".14")*N.sqrt())
        assert 4+30*(PI*N/deficit).sqrt() < D(".086")*N


@lru_cache(maxsize=128)
def scale(n):
    q = 1/(D(4)*n*n/25-D(17)/16).sqrt()
    return q, 1/(D(n).sqrt()*n)


@lru_cache(maxsize=512)
def peak(n, i):
    q, _ = scale(n)
    E = (-PI*q*i/2).exp()
    center = E*(1+q*q*(D("2.25")-11*E/16))
    width = 30*E*q**3+PAD
    return center-width, center+width


def amplitude(n, i, mode, worst):
    lo, hi = peak(n, i)
    noise = (mode*(-1)**i if mode else worst)*scale(n)[1]
    return lo+noise, hi+noise


def visible(n, i, mode):
    lo, hi = amplitude(n, i, mode, -1)
    if lo > TEN+PAD:
        return True
    assert hi < TEN-PAD, ("open gate", n, i, mode)
    return False


def last(n, mode):
    # Use the leading envelope to seed the bracket only.
    center = floor(2*D(10).ln()/(PI*scale(n)[0]))
    while visible(n, center+1, mode):
        center += 1
    while not visible(n, center, mode):
        center -= 1
    assert 586*n//1000 <= center <= 587*n//1000
    assert not visible(n, center+1, mode)
    return center


def trial(n, mode, s):
    first = n//2
    while True:
        lo, hi = amplitude(n, first, mode, -1)
        if hi < F-PAD:
            break
        assert lo > F+PAD
        first += 1
    j = first+2+s
    lo, hi = amplitude(n, j, mode, 1)
    m = floor(30*(PI/(1-lo/F)).sqrt())
    assert m+PAD < 30*(PI/(1-lo/F)).sqrt()
    assert 30*(PI/(1-hi/F)).sqrt() < m+1-PAD, ("open floor", n, mode, s)
    v = last(n, mode)
    return first, j, m, v


def controls():
    for parity, cap in enumerate(CAPS):
        pending = {-1, 0, 1}
        rows = {}
        for n in range(cap-2+parity, 59999, -2):
            for mode in list(pending):
                ell, j, m, v = trial(n, mode, -1)
                if j+m > v:
                    assert 2*j-n == 2+parity
                    rows[mode] = (parity, mode, cap, n, ell, j, m, j+m-v)
                    pending.remove(mode)
            if not pending:
                break
        assert not pending
        for mode in (-1, 0, 1):
            yield rows[mode]


def tests(bounds):
    counts = sorted({line[3]+i for line in bounds if line[1] for i in (0, 4)})
    for n in counts:
        for row in wave.run(n):
            _, mode, s, v, ell, j, m = row[:7]
            assert (ell, j, m, v) == trial(n, mode, s)
            assert bool(row[10]) == (j+m <= v)
            yield row


def write(name, header, rows):
    with (HERE/name).open("w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    margins()
    bounds = list(controls())
    for line in bounds:
        print("536", *line)
    examples = list(tests(bounds))
    write("controls.csv", "parity mode cap last first j m missing", bounds)
    write("tests.csv", wave.COLUMNS, examples)
    complete = [line for line in examples if line[10]]
    misses = sum(x[-3:] != (x[0], x[5], x[2]) for x in complete)
    print(len(complete), "complete,", misses, "wrong readings")
