"""310. Enclose the slow equation by bounding the defect of each polynomial."""
import csv
from fractions import Fraction
from math import ceil, factorial, floor
from pathlib import Path


SCALE = 1 << 384
UNIT = 10**8
ORDER = 64


def product(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def dot(a, b, j):
    return sum(a[k]*b[j-k] for k in range(j+1))


def polynomial(point, c):
    # Local variable runs from 0 through 1. u,v,w are scaled once,
    # p=u²+c w twice. Rounded coefficients specify an exact polynomial.
    u, v, w = ([x] for x in point)
    p = []
    q = SCALE**2
    for j in range(ORDER):
        p.append(dot(u, u, j)+c*SCALE*w[j])
        acceleration = q*(2*u[j]-v[j])-2*dot(p, u, j)
        u.append(v[j]//(16*(j+1)))
        v.append(acceleration//(32*(j+1)*q))
        w.append(-w[j]//(32*(j+1)))
    return u, v, w


def defect(u, v, w, c):
    # Sum absolute coefficients of 32 SCALE³ times the exact residual.
    assert max(sum(map(abs, a)) for a in (u, v, w)) <= 2*SCALE
    cubic = product(product(u, u), u)
    wu = product(w, u)
    du = dv = dw = 0
    q = SCALE**2
    for j, cube in enumerate(cubic):
        r = 2*cube
        if j < len(wu):
            r += 2*c*SCALE*wu[j]
        if j <= ORDER:
            a, b, d = (-2*v[j], v[j]-2*u[j], w[j])
            if j < ORDER:
                k = 32*(j+1)
                a += k*u[j+1]
                b += k*v[j+1]
                d += k*w[j+1]
            du += abs(a)*q
            dw += abs(d)*q
            r += b*q
        dv += abs(r)
    return ceil(Fraction(max(4*du, dv, 4*dw), 128*q))  # units of 1/SCALE


def square(lo, hi):
    a, b = lo**2, hi**2
    return (Fraction(0) if lo <= 0 <= hi else min(a, b)), max(a, b)


def capture(point, error):
    u, v, _ = point
    x = (Fraction(u-error, SCALE), Fraction(u+error, SCALE))
    y = (Fraction(v-4*error, SCALE), Fraction(v+4*error, SCALE))
    a, b = square(*x)
    e = tuple(s/2+t/4 for s, t in zip(square(*y), square(1-b, 1-a)))
    return [z for l, h in (x, y, e) for z in (floor(UNIT*l)-1, ceil(UNIT*h)+1)]


def bounds(time, upper):
    cost = Fraction(9, 2)*Fraction(3, 8)**time
    total = Fraction(upper, UNIT)+cost
    a = Fraction(time, 8)
    lower = sum(a**k/factorial(k) for k in range(17))
    higher = lower + a**17/factorial(17)/(1-a/18)
    assert lower > 6 or higher < 6
    return upper, cost, total, int(total < Fraction(9, 64)), int(lower > 6)


def write(name, header, rows):
    with Path(__file__).with_name(name).open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


def solve():
    samples, tests = [], []
    for c, launch in enumerate(("standing", "traveling"), 1):
        point = (SCALE//2, 0, SCALE)
        error = 0
        for step in range(1, 257):
            p = polynomial(point, c)
            error = (3*(error+defect(*p, c))+1)//2
            point = tuple(map(sum, p))
            if step % 32:
                continue
            t = step//16
            row = capture(point, error)
            samples.append((launch, t, *row))
            if t in (6, 16):
                tests.append((launch, t, *bounds(t, row[-1])))
    write("capture.csv", "launch time u_lo u_hi v_lo v_hi e_lo e_hi", samples)
    write("bounds.csv", "launch time e_hi tail total below_barrier short_wave", tests)
    print("310 saved", len(samples), "enclosures and", len(tests), "tail tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    solve()
