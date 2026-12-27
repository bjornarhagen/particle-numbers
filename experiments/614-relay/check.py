"""Independent quadratic-mode forcing and direct Taylor propagation."""

import argparse
import csv
from decimal import Decimal as D, localcontext
from functools import lru_cache
from itertools import product
from math import ceil, cos, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
TRIPLES = ((7, 17, 13), (23, 47, 37))


@lru_cache(None)
def limit(p, q, m, e, s, t):
    # Decompose the input into three vector modes. Force each
    # ordered pair separately, then solve the zero-start oscillators.
    with localcontext() as ctx:
        ctx.prec = 50
        root = D(3).sqrt()
        k = e*(D(p*p)/D(m*m)-1)/root
        mu = D(s+t)/3
        x = {p: [mu/2]*3+[-e*mu*root/2],
             q: [mu/2]*3+[e*mu*root/2], m: [s-mu, t-mu, -mu, D(0)]}

        def g(z):
            return [v-k*z[3] for v in z[:3]]+[z[3]-k*sum(z[:3])]

        result = D(0)
        for i, j in product(x, repeat=2):
            u, v = x[i], x[j]
            square = g([a*b for a, b in zip(u, v)])
            f = [-a-2*b*c for a, b, c in zip(square, u, g(v))]
            mean = sum(f[:3])/3
            for n, proj in ((q, (mean+e*f[3]/root)/2), (p, (mean-e*f[3]/root)/2),
                            (m, f[2]-mean)):
                for r in (i-j, i+j):
                    assert r % 2 == 0 and n % 2 == 1
                    diff = D(2*(n*n-r*r))/D(m*m)
                    # cos(r*pi) - cos(n*pi) = 2 cancels product-to-sum's 1/2.
                    result += proj/diff
        return float(result)


def advance(z, velocity, dt, k, a):
    positions = [[u, v] for u, v in zip(z, velocity)]
    forces = [[], [], [], []]
    for n in range(15):
        x, y, d, b = [-2*h[n]-a*sum(h[j]*h[n-j] for j in range(n+1)) for h in positions]
        rhs = (x-k*b, y-k*b, d-k*b, b-k*(x+y+d))
        for val, curve, force in zip(rhs, positions, forces):
            force.append(val)
            full = val+a*sum(curve[j]*force[n-j] for j in range(n+1))
            curve.append(full/((n+1)*(n+2)))
    pos = []
    vel = []
    for h in positions:
        u = h[-1]
        v = 16*u
        for j in range(15, 0, -1):
            u = h[j]+dt*u
            v = j*h[j]+dt*v
        pos.append(h[0]+dt*u)
        vel.append(v)
    return pos, vel


def trial(rate, triple, a6, e, s, t, i=0, j=0):
    p, q, m = triple
    a = a6*1e-6
    alpha, beta = i/64, j/2
    k0 = e*(p*p-m*m)/(m*m*sqrt(3))
    k = k0+sqrt(a)*alpha
    assert 3*k*k < 1
    pos = [2*v/(sqrt(1+2*a*v)+1) for v in (s, t, 0, 0)]
    vel = [0.]*4
    avg = (pos[0]+pos[1])/3
    period = m*pi/sqrt(2)
    time = peak = 0.
    for n in range(1, 2 if i or j else 4):
        end = n*period+beta*sqrt(sqrt(a))
        steps = ceil(rate*(end-time))
        dt = (end-time)/steps
        for _ in range(steps):
            pos, vel = advance(pos, vel, dt, k, a)
            x, y, d, b = [r*(2+a*r) for r in pos]
            potential = sum((u-k*b)**2 for u in (x, y, d))+(1-3*k*k)*b*b
            energy = sum(u*u for u in vel)/2+potential/4
            peak = max(peak, abs(energy-2)/2)
        time = end
        w1 = sqrt(2*(1+k*sqrt(3)))
        w2 = sqrt(2*(1-k*sqrt(3)))
        # Difference of cosines evaluated with the known odd return angles.
        def shift(w, index):
            return sin((w*time-n*pi*index)/2)**2

        linear = 0.
        if i or j:
            linear = avg*(shift(w1, p)+shift(w2, q)-2*shift(sqrt(2), m))/a
        main = limit(p, q, m, e, s, t)*(n % 2)
        # Sum the two second-order phase shifts. For a time perturbation
        # the leading order is fourth in time.
        wp, wq = p*sqrt(2)/m, q*sqrt(2)/m
        perturb = 3*period**2*alpha**2*(wp**-2+wq**-2)/4
        perturb -= beta**4*(wp**4+wq**4-8)/48
        predicted = main+perturb*(s+t)/3
        z = pos[2]/a
        reading = 2*z+pos[2]**2
        score = s*t*reading
        verdict = -1 if abs(score) <= 1e-7 else int(score > 0)
        yield n, (z, linear, predicted, reading, score, verdict, int(score > .25)), peak


def simulate(rate, verbose):
    tests, controls = {}, {}
    drift = 0.
    for triple, a, e, s, t in product(TRIPLES, (1, 100, 10000, 50000), *[(-1, 1)]*3):
        for n, row, change in trial(rate, triple, a, e, s, t):
            tests[triple[-1], a, e, s, t, n] = row
            drift = max(drift, change)
    for a, s, t, sign in product((1, 10000), *[(-1, 1)]*3):
        offsets = ((1, 0), (2, 0), (4, 0), (0, 1), (0, 2), (0, 4), (0, 6))
        for i, j in offsets:
            _, row, change = next(trial(rate, TRIPLES[0], a, 1, s, t, sign*i, sign*j))
            controls[a, s, t, sign*i, sign*j] = row
            drift = max(drift, change)
    if verbose:
        print("steps/unit", rate, "drift", drift, flush=True)
    assert drift < 1e-6 and len(tests) == 192 and len(controls) == 112
    return tests, controls


def check(name, labels, width, low, high, details):
    refinement = cross = weak = (0.,)
    with (HERE/name).open(newline="") as handle:
        rows = csv.reader(handle)
        assert next(rows) == (labels+" position linear predicted read margin hit safe").split()
        for key, raw in zip(sorted(high), rows, strict=True):
            assert key == tuple(map(int, raw[:width]))
            for j, (old, new, saved) in enumerate(zip(low[key], high[key], raw[width:], strict=True)):
                if j < 5:
                    denom = max(1., abs(new))
                    y = int(saved)/1e9
                    refinement = max(refinement, (abs(old-new)/denom, key, j))
                    cross = max(cross, (abs(y-new)/denom, key, j))
                    if j == 4 and abs(new) < 1e-5:
                        weak = max(weak, (abs(y-new), key, j, y, new))
                else:
                    assert old == new == int(saved), (key, j, old, new, saved)
    if details:
        print(name, "refinement", refinement, "cross", cross, "near zero", weak, flush=True)
    assert max(refinement[0], cross[0]) < 1e-6 and weak[0] < 1e-7


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    a, b = simulate(8, details)
    c, d = simulate(16, details)
    check("tests.csv", "m a6 e s t n", 6, a, c, details)
    check("controls.csv", "a6 s t alpha64 beta2", 5, b, d, details)
    print("614 verified 192 half-turns and 112 challenges")
