"""315. Independent Taylor propagation with integer centers and error radii."""
import argparse
import csv
from fractions import Fraction as Q
from functools import cache
from math import isqrt
from pathlib import Path


UNIT = 1 << 256
ZERO = (0, 0)
ONE = (UNIT, 0)


def plus(a, b):
    return (a[0]+b[0], a[1]+b[1])


def times(a, n):
    return a[0]*n, a[1]*abs(n)


def over(a, n):
    # The center always rounds down. Cover that shift with extra radius.
    x, t = divmod(a[0], n)
    return x, (t+a[1]+n-1)//n


def term(a, b, i):
    x = error = 0
    for k in range(i+1):
        p, m = a[k]
        q, n = b[i-k]
        x += p*q
        error += abs(p)*n+abs(q)*m+m*n
    return over((x, error), UNIT)


def columns(start, h, n, positive=False):
    # Track w=c exp(−t/2) on its own. Its c derivative is w/c.
    pol = [[pair] for pair in start]
    u, v, w = pol[:3]
    if len(pol) >= 6:
        d, dp, dc = pol[3:6]
    if len(pol) == 9:
        r, a, b = pol[6:]
    force, jacobian = [], []
    sig = 1 if positive else -1
    for i in range(n):
        factor = h*(i+1)
        square = term(u, u, i)
        coeff = plus(ONE if i == 0 else ZERO, times(plus(w[i], square), sig))
        force.append(coeff)
        speed = plus(times(term(u, force, i), 2), times(v[i], sig))
        if len(pol) >= 6:
            jacobian.append(plus(coeff, times(square, 2*sig)))
            load = plus(times(term(u, dc, i), 2), dp[i])
            change = plus(times(term(d, jacobian, i), 2), times(load, sig))
            d.append(over(dp[i], factor))
            dp.append(over(change, 2*factor))
            dc.append(over(times(dc[i], sig), 2*factor))
        if len(pol) == 9:
            a.append(over(square, factor))
            b.append(over(term(r, u, i), factor))
            r.append(over(times(r[i], sig), 4*factor))
        u.append(over(v[i], factor))
        v.append(over(speed, 2*factor))
        w.append(over(times(w[i], sig), 2*factor))
    return pol


@cache
def tails(size, h, n):
    major = [times(ONE, x) for x in (2, 1, 2, 128, 384, 1, 1, 36, 6)][:size]
    return [sum(q[-1]) for q in columns(major, h, n, True)]


def integrate(c, steps, size, h=8, n=64):
    state = [over(ONE, 2), ZERO, c, ZERO, ZERO, ONE, ONE, ZERO, ZERO][:size]
    remainder = tails(size, h, n)
    for _ in range(steps):
        if size > 3:
            for (x, radius), cap in zip(state[3:5], (64, 192)):
                assert abs(x)+radius <= cap*UNIT
        state = [(sum(m for m, r in q), sum(r for m, r in q)+err)
                 for q, err in zip(columns(state, h, n-1), remainder)]
        yield state


def box(pair):
    x, err = pair
    return Q(x-err, UNIT), Q(x+err, UNIT)


def rows(name, cols):
    with Path(__file__).with_name(name).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == cols.split()
        yield from table


def uniform(details, misses):
    table = rows("strip.csv", "group u_lo u_hi f_hi d_hi dp_hi")
    for part in (0, 1):
        row = next(table)
        assert row[0] == str(part)
        lo, hi = Q(row[1])/100, Q(row[2])/100
        energy = Q(row[3])/1000
        if part:
            d, e = Q(row[4])/100, Q(row[5])/100
        else:
            assert row[4:] == ["", ""]
        for j in range(256):
            c = (1025+512*part+2*j)*(UNIT//1024), UNIT//1024
            *_, state = integrate(c, 40, 6 if part else 3, h=16, n=18)
            u, v, w = map(box, state[:3])
            assert lo <= u[0] <= u[1] <= hi and u[0] > 0 and w[1] < 1
            f = max(map(abs, v))**2/2-(1-w[1])*u[0]**2/2+u[1]**4/4
            assert f <= energy
            if part:
                assert box(state[3])[1] <= d and box(state[4])[1] <= e
        if details:
            print("strip", part, "saved bounds", row[1:])
        if part:
            if not (lo > 0 and hi < Q(35, 100) and energy < Q(3, 100) and d < 0 and e < 0):
                misses.append("strip")
        elif not (lo > 0 and energy < 0):
            misses.append("positive")
    assert next(table, None) is None


def slope(state, c, speed):
    u, v, _, d, dp, _, r, a, b = map(box, state)
    assert 0 < u[0] <= u[1] < Q(1, 100) and v[1] < 0
    assert max(d[1], dp[1]) < 0 < min(a[0], b[0], r[0])
    missing = u[1]**2/2
    k = -dp[0]-3*d[0]/2+Q(1, 100)
    low = (u[1]*dp[0]-v[0]*d[0])/r[0]**2-missing
    high = (u[0]*dp[1]-v[1]*d[1])/r[1]**2+4*u[1]**3*k/(3*r[0]**2)
    assert low <= high < 0
    small = speed[0]*(a[0]**2/2+c[0]*b[0]**2/16)
    big = speed[1]*((a[1]+missing)**2/2+c[1]*(b[1]+u[1]*r[1])**2/16)
    return low/small, high/big


def narrow(details, misses):
    data = rows("bracket.csv", "quantity units lo hi")

    def verify(name, interval, scale=10**9, refined=None):
        key, unit, a, b = next(data)
        assert key == name and int(unit) == scale
        lo, hi = Q(a)/scale, Q(b)/scale
        if not lo <= interval[0] <= interval[1] <= hi:
            print(name, "original enclosure extends outside saved bounds",
                  tuple(map(float, interval)), "saved", (float(lo), float(hi)))
            assert refined is not None, name
            if name == "direction":
                assert -8 < interval[0] <= interval[1] < -1
                if interval[1]-interval[0] >= Q(1, 50):
                    misses.append("original ratio width")
        if refined is not None:
            assert lo <= refined[0] <= refined[1] <= hi, name
            if details:
                print(name, "enclosure after four subdivisions", tuple(map(float, refined)))
        if details:
            print(name, "between", str(lo), "and", str(hi))
        return lo, hi

    lower = 19106916832
    for i, label in enumerate(("lower", "upper")):
        point = over(times(ONE, lower+i), 10**10)
        *_, last = integrate(point, 128, 3)
        for j, key in enumerate(("_u16", "_v16")):
            lo, hi = verify(label+key, box(last[j]))
            if not (lo > 0 if i == 0 else hi < 0):
                misses.append(label+key)
    c = over(((2*lower+1)*UNIT, UNIT), 2*10**10)
    points = list(integrate(c, 64, 9))
    early = [box(pts[0]) for pts in points[:20]]+[box(over(ONE, 2))]
    lo, hi = verify("early_min", tuple(map(min, zip(*early))))
    if lo <= Q(1, 16):
        misses.append("early")
    # After the original u8 containment miss, retain that check and
    # separately split the same bracket to reduce interval dependency.
    pieces = []
    for j in range(4):
        piece = over(((8*lower+2*j+1)*UNIT, UNIT), 8*10**10)
        *_, final = integrate(piece, 64, 9)
        pieces.append(final)

    def join(intervals):
        pairs = list(intervals)
        return min(z[0] for z in pairs), max(z[1] for z in pairs)

    x = verify("u8", box(points[-1][0]), refined=join(box(p[0]) for p in pieces))
    v = verify("v8", box(points[-1][1]), refined=join(box(p[1]) for p in pieces))
    if not (0 < x[0] and x[1] < Q(1, 100) and v[1] < 0):
        misses.append("at eight")
    speed = (Q(isqrt((lower-10**10)*10**30), 10**20),
             Q(1+isqrt((lower+1-10**10)*10**30), 10**20))
    lo, hi = verify("speed", speed, 10**12)
    assert lo > Q(95, 100) and hi < 1
    parameters = Q(lower, 10**10), Q(lower+1, 10**10)
    ratio = slope(points[-1], parameters, speed)
    finer = join(slope(p, parameters, speed) for p in pieces)
    lo, hi = verify("direction", ratio, 10**4, finer)
    if not (-8 < lo and hi < -1 and hi-lo < Q(1, 50)):
        misses.append("ratio")
    assert next(data, None) is None


def check(details):
    misses = []
    narrow(details, misses)
    uniform(details, misses)
    print("315 checked 512 parameter intervals and 9 bracket bounds.",
          "Whole-bracket signs and four-piece containment checked.",
          "Sign or width misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
