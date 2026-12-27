"""A posteriori bounds for the four-field relay, integer Taylor trajectories."""

import csv
from fractions import Fraction as Q
from math import ceil, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = 10**90
TIME = 10**18
DEG = 48
RATE = 16
MILLION = 10**6


def old():
    path = ROOT/"tests614.csv"
    if not path.is_file():
        path = ROOT.parent/"614-relay"/"tests.csv"
    with path.open(newline="") as stream:
        return {(int(r['m']), int(r['s']), int(r['t'])): int(r['read'])
                for r in csv.DictReader(stream)
                if r['e'] == r['n'] == '1' and
                (r['m'], r['a6']) in (('13', '10000'), ('37', '50000'))}


def nominal(m):
    # Bound argument pi/sqrt(2) by Machin's identity and integer squares.
    def atan(q, count):
        return sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(count))

    lower = 16*atan(5, 24)-4*atan(239, 25)
    upper = 16*atan(5, 25)-4*atan(239, 24)
    d = 10**30
    r = isqrt(2*d*d)
    stamp = int(TIME*m*lower*d/(r+1))
    assert TIME*m*upper*d/r < stamp+1
    return stamp


def segment(position, slope, edge):
    """Construct coefficients in u=16*(t-start) and sum all force defects."""
    y = [[x, v] for x, v in zip(position, slope)]
    g = [[] for _ in y]
    defect = 0
    for n in range(3*DEG+1):
        if n <= 2*DEG:
            indices = range(max(0, n-DEG), min(n, DEG)+1)
            us = [int(n == 0)*S**2-sum(r[j]*r[n-j] for j in indices) for r in y]
            for i in range(4):
                coupling = us[3] if i != 3 else sum(us[:3])
                g[i].append(S*us[i]+edge*coupling)
        mult = RATE**2*(n+1)*(n+2)*S**3
        indices = range(max(0, n-2*DEG), min(n, DEG)+1)
        for r, w in zip(y, g):
            force = sum(r[j]*w[n-j] for j in indices)
            if n+2 <= DEG:
                r.append((force+mult//2)//mult)
                defect += abs(force-mult*r[-1])
            else:
                defect += abs(force)
    bound = max(abs(r[0]-S)+sum(map(abs, r[1:])) for r in y)
    b6 = (bound*MILLION+S-1)//S
    assert b6 < 200000
    return y, b6, defect


def propagate(energy, offset, b6, defect):
    # energy is the error norm times S. offset includes floor errors.
    b = Q(b6+100, MILLION)
    u = b*(2+b)
    growth = Q(19, 5)*u
    forcing = Q(defect, S**3)+Q(7, 2)*(1+b)*u*offset
    assert growth < RATE
    result = ceil((RATE*energy+forcing)/(RATE-growth))
    assert 4*result*10000 < 3*S
    return result


def enclose(pieces, start, stop, column, unit):
    # Closed grid intervals in 10^-18 units. Horner rounding is outward
    # at every multiplication. The certified receiver stays positive.
    lower, upper = 3*S, 0
    for j in range(start*RATE//TIME, stop*RATE//TIME+1):
        poly, *errors = pieces[j]
        lo = max(0, start*RATE-j*TIME)
        hi = min(TIME, stop*RATE-j*TIME)
        assert 0 <= lo <= hi <= TIME
        a = b = 0
        for v in reversed(poly):
            a = v+min(lo*a, hi*a)//TIME
            b = v-(-max(lo*b, hi*b)//TIME)
        width = (4*errors[column]+2)//3
        lower = min(lower, a-width)
        upper = max(upper, b+width)
    assert 0 < lower <= upper
    return (unit*lower*lower//S**2-unit, -(-unit*upper*upper//S**2)-unit)


def run(m, s, t, reading):
    p, amp, tolerance = ((7, 1, 10**82) if m == 13 else (23, 5, 10**30))
    setting = 10**83 if m == 13 else tolerance
    edge = isqrt((m*m-p*p)**2*S*S//(3*m**4))
    assert 12*edge < 5*S and 3*(32*edge)**2 < (23*S)**2
    pos = [isqrt(S*S*(100+2*amp*v)//100) for v in (s, t, 0, 0)]
    rate = [0]*4
    stamp = nominal(m)
    finish = (stamp+1+TIME)*RATE//TIME+1
    pieces = []
    nominal_err = 5
    perturbed_err = 5*(tolerance+1)
    max_b = max_defect = 0
    for _ in range(finish):
        y, b, defect = segment(pos, rate, edge)
        max_b = max(b, max_b)
        max_defect = max(defect, max_defect)
        nominal_err = propagate(nominal_err, 1, b, defect)
        perturbed_err = propagate(perturbed_err, setting+1, b, defect)
        pieces.append((y[2], nominal_err, perturbed_err))
        pos = [sum(r) for r in y]
        rate = [sum(i*v for i, v in enumerate(r)) for r in y]
    decade = len(str(S**4//max_defect))-1
    center = enclose(pieces, stamp, stamp+1, 0, 10**12)
    radius = -(-perturbed_err*10**12//S)
    result = (m, s, t, reading, max_b, decade, radius, *center)
    offset = TIME//128
    table = []
    for j in range(-128, 128):
        start = stamp+j*offset
        lo, hi = enclose(pieces, start, start+offset+1, 1, 10**9)
        table.append((m, s, t, j, lo, hi))
    print("summary", result, "steps", finish, "T18", stamp, flush=True)
    return result, table


def save(name, header, rows):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    tests, controls = [], []
    for key, reading in sorted(old().items()):
        if key[0] == 13 or key[1:] == (-1, -1):
            result, intervals = run(*key, reading)
            tests.append(result)
            controls.extend(intervals)
    assert len(tests) == 5 and len(controls) == 1280
    save("tests.csv", "m s t read614 b6 defect radius12 lo12 hi12", tests)
    save("controls.csv", "m s t j lo9 hi9", controls)
