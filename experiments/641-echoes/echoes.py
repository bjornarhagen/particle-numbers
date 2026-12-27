"""Two semi-infinite strings and a fixed impedance step. No contact switches."""

import csv
from cmath import exp
from functools import lru_cache
from itertools import product
from math import ceil, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FORMAT = ("mode j y8 s t8 limit score answer launch rejected "
          "outgoing1 outgoing2 returned E link")
UNIT = 10**12
OMEGA = sqrt(2)
T = pi/OMEGA
DELTA = .01
HOLD = (0, 1, 4)


def apparatus(mode, y, s):
    x = y-s
    r = 1/sqrt(32)
    d = T+{6: -.02, 7: .02, 8: .4}.get(mode, 0.)
    delay = T+{9: -.4, 10: .4}.get(mode, 0.)
    if mode in (1, 2):
        if mode == 2:
            y /= 1-r*r
        r = 0.
    elif mode == 3:
        r = -r
    elif mode == 4:
        x = 0.
    elif mode == 5:
        x = y-(s+1 if s < 1 else -1)
    return x, y, r, d, delay


def rate(state, f1, f2, df1, df2):
    # x=C-1, q=b-2f, g=q+f. Integrate outgoing energy at each endpoint.
    x, v, q1, q2, _, _ = state
    c = 1+x
    b1, b2 = q1+2*f1, q2+2*f2
    force = -c*(x*(2+x)+2*(b1*b1+b2*b2))
    k = -2*c*c
    a, b = k*b1, k*b2
    return v, force, a, b, (df1+a)**2, (df2+b)**2


def evolve(state, length, n, channel=0, amp=0., reflection=0.):
    # During the first echo use a copy of the earlier state to reconstruct
    # exactly which outgoing signal is in flight. No interpolation across edges.
    def derivative(u, z):
        f = amp*sin(pi*u)**2 if channel else 0.
        df = amp*pi*sin(2*pi*u)/length if channel else 0.
        if len(z) == 6:
            if channel == 1:
                return rate(z, f, 0., df, 0.)
            return rate(z, 0., f, 0., df)
        past = z[6:]
        earlier = rate(past, 0., f, 0., df)
        arrived = reflection*(f+past[3])
        slope = reflection*(df+earlier[3])
        return rate(z[:6], 0., arrived, 0., slope)+earlier

    def plus(z, v, dt):
        return tuple(a+b*dt for a, b in zip(z, v))

    dt = length/n
    z = state
    for i in range(n):
        middle = (i+.5)/n
        a = derivative(i/n, z)
        b = derivative(middle, plus(z, a, dt/2))
        c = derivative(middle, plus(z, b, dt/2))
        e = derivative((i+1)/n, plus(z, c, dt))
        z = tuple(x+dt/6*(p+2*(q+r)+s) for x, p, q, r, s in zip(z, a, b, c, e))
    return z


@lru_cache(None)
def prefix(n, h, x, d):
    z = evolve((0.,)*6, h, n, 1, sqrt(2*DELTA*x/3))
    return evolve(z, d-h, ceil(n*(d-h)))


@lru_cache(None)
def simulate(n, h, x, y, r, d, delay):
    assert d > delay/2 and d > h and delay > h+max(HOLD)/8
    first = prefix(n, h, x, d)
    amp = sqrt(2*DELTA*y/3)
    z = evolve(first, h, n, 2, amp)
    z = evolve(z, delay-h, ceil(n*(delay-h)))
    z = evolve(z+first, h, n, 2, amp, r)
    unit_cost = DELTA*pi*pi/(3*h)
    launch = (x+y/(1-r*r))*unit_cost
    rejected = unit_cost*y*r*r/(1-r*r)
    limit = abs(r*r*y+exp(1j*OMEGA*delay)*(y+x*exp(1j*OMEGA*d)))
    previous = 0.
    series = []
    for tick in HOLD:
        wait = tick/8-previous
        previous = tick/8
        if wait:
            z = evolve(z, wait, ceil(n*wait), reflection=r)
        # Direct incoming pulses have finished. The reflected tail need not vanish.
        offset, v, q1, q2, g1, g2 = z[:6]
        coupled = (1+offset)**2*(q1*q1+(q2+2*r*z[9])**2)
        e = v*v/2+(offset*(2+offset))**2/4
        level = sqrt(e/2)/(DELTA*h)
        series.append((limit, level, launch, rejected, g1, g2, r*r*z[11], e, coupled))
    return series


def decide(level):
    if level == .5 or level == 1.:
        return 2
    return 0 if level < .5 else 1 if level < 1 else -1


def imbalance(row):
    launch, rejected, g1, g2, back, observer, links = row[2:]
    return abs(rejected+g1+g2-back+observer+links-launch)/launch


def generate(control):
    rows = []
    shift = balance = 0.
    modes = range(1, 11) if control else (0,)
    widths = (1, 16) if control else (1, 4, 16, 64)
    for mode, j, y8, s in product(modes, widths, (34, 44, 54, 65, 76, 86, 95), (-1, 0, 1)):
        args = (j/512, *apparatus(mode, y8/8, s))
        rough, fine = (simulate(n, *args) for n in (96, 192))
        for tick, a, b in zip(HOLD, rough, fine, strict=True):
            key = mode, j, y8, s, tick
            shift = max(shift, *(abs(x-y) for x, y in zip(a, b)))
            balance = max(balance, imbalance(a), imbalance(b))
            nums = tuple(round(UNIT*v) for v in b)
            answer = decide(b[1])
            assert answer == decide(a[1]) == decide(nums[1]/UNIT), (key, a, b)
            assert shift < 1e-6 and balance < 1e-6, (key, shift, balance)
            rows.append((*key, *nums[:2], answer, *nums[2:]))
    return rows, shift, balance


if __name__ == "__main__":
    for name, control in (("tests", False), ("controls", True)):
        records, shift, balance = generate(control)
        print(name, len(records), "max refinement and relative balance error", shift, balance)
        with (ROOT/(name+".csv")).open("w", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(FORMAT.split())
            out.writerows(records)
