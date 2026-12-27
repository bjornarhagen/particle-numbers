"""Find two radial rates without a fold estimate of either rate."""
import csv
from math import asin, cos, sin, sinh, sqrt
from pathlib import Path

import numpy as np

import modes
import profiles as p
import spectrum


HERE = Path(__file__).resolve().parent
COUPLINGS = (4.45, 4.5, 4.55)
GRIDS = ((.25, 128, .1), (.125, 128, .05))
PROBES = np.geomspace(.0002, .0064, 9)
FIELDS = ("g h width dt j pairing delta w_fold q_fold a b "
          "wc qc residual_c probes_c state_c sigma wd qd residual_d probes_d state_d growth "
          "ratio correction")


def polished(r, f, w):
    for _ in range(2):
        f = f+p.linear(r, f, w, p.force(r, f, w))
    return f


def charge(r, f, w, dt):
    return p.charge(r, f, w)*sqrt(1-(w*dt/2)**2)


def slope(r, f, w, dt):
    scale = sqrt(1-(w*dt/2)**2)
    return scale*p.slope(r, f, w)-p.charge(r, f, w)*w*dt**2/(4*scale)


def minimum(r, dt):
    left = p.solve(r, .988)
    right = p.solve(r, .993, p.solve(r, .990, left))

    def derivative(r, f, w):
        return slope(r, polished(r, f, w), w, dt)

    w, f = p.root(r, (.988, left), (.993, right), derivative)
    f = polished(r, f, w)
    center = slope(r, f, w, dt)

    def coefficients(eps):
        lo, hi = (derivative(r, p.solve(r, t, f), t) for t in (w-eps, w+eps))
        return np.array([(hi-lo)/(4*eps), (hi+lo-2*center)/(6*eps**2)])

    a, b = (4*coefficients(5e-6)-coefficients(1e-5))/3
    return w, f, charge(r, f, w, dt), a, b


def stationary(r, dt, fold, sign, delta, by_frequency):
    w0, seed, q0, a, _ = fold
    w = w0+sign*sqrt(delta/a)
    for _ in range(10):
        f = polished(r, p.solve(r, w, seed), w)
        q = charge(r, f, w, dt)
        if by_frequency or abs(q-q0-delta) < 1e-12:
            if (w-w0)*sign <= 0:
                raise ArithmeticError("wrong branch")
            return w, f, q
        w -= (q-q0-delta)/slope(r, f, w, dt)
        seed = f
    raise ArithmeticError("unresolved charge")


def count_at(r, f, w, dt, sign):
    # Both phase and amplitude vanish at the outer wall. For oscillations
    # use 37 directly. For growth reverse the sign of the phase equation
    # as in 17. Use the current coupling in both stationary matrices.
    matrix, _ = spectrum.operators(r, f, w, dt, exterior=False)
    if sign < 0:
        return lambda rate: spectrum.negatives(*matrix(rate))
    a, b, c, d, _ = matrix(0.)
    theta = 2*asin(w*dt/2)
    h = r[0]

    def count(rate):
        x = (2*h*sinh(rate*dt/2)/dt)**2
        y = cos(theta)*x
        k = 2*h*h*sin(theta)*sinh(rate*dt)/dt**2
        return modes._inertia(a+x, b, c+y, d+y, k)

    return count


def crossing(count, sign):
    samples = []
    try:
        samples.extend(count(rate) for rate in PROBES)
        # A single crossing of the expected type must be bracketed.
        end = 1-sign
        i = samples.count(1)
        if i in (0, len(samples)) or samples != [1]*i+[end]*(len(samples)-i):
            return samples, "scan", None
        lo, hi = PROBES[i-1:i+1]
        for _ in range(32):
            mid = (lo+hi)/2
            value = count(mid)
            if value == 1:
                lo = mid
            elif value == end:
                hi = mid
            else:
                return samples, "count", None
        return samples, "ok", (lo+hi)/2
    except ArithmeticError:
        return samples, "pivot", None


def scan(grid):
    h, width, dt = grid
    r = p.interior(h, width)
    fold = minimum(r, dt)
    w0, _, q0, a, b = fold
    cache = {}

    def branch(sign, delta, by_frequency=False):
        key = sign, delta, by_frequency
        if key not in cache:
            try:
                w, f, q = stationary(r, dt, fold, *key)
            except ArithmeticError:
                return (None, None, None, "", "stationary", None)
            residual = abs(p.force(r, f, w)).max()
            counts, status, rate = crossing(count_at(r, f, w, dt, sign), sign)
            cache[key] = w, q, residual, " ".join(map(str, counts)), status, rate
        return cache[key]

    for j in range(3, 9):
        delta = 4.**-j
        for name in ("charge", "frequency", "unequal"):
            compact = branch(-1, delta, name == "frequency")
            diffuse = branch(1, 4*delta if name == "unequal" else delta, name == "frequency")
            sigma, growth = compact[-1], diffuse[-1]
            ratio = growth/sigma if sigma and growth else None
            correction = (1-ratio)/sqrt(delta) if ratio and name != "unequal" else None
            yield (p.G, *grid, j, name, delta, w0, q0, a, b, *compact, *diffuse, ratio, correction)


def main():
    old = p.G
    try:
        with (HERE/"rates.csv").open("w", newline="") as file:
            writer = csv.writer(file, lineterminator="\n")
            writer.writerow(FIELDS.split())
            for g in COUPLINGS:
                p.G = g
                for grid in GRIDS:
                    writer.writerows(scan(grid))
                    file.flush()
                    print("g", g, "grid", grid, flush=True)
    finally:
        p.G = old


if __name__ == "__main__":
    main()
