"""Confirm frozen settings from 671 on coupled paths with new seeds."""

import csv
import random
from itertools import product
from math import cos, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
N = 16384
ARMS = {1: (1, 1, 80), 2: (1, 2, 60), 3: (64, 1, 80)}
WEIGHTS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
NOISE = [[q for q, w in enumerate(law, -2) for _ in range(w)] for law in WEIGHTS]
SPLIT = 3.1e-9
WIDTH = 1e-5  # twice the allowed score error


def table(local, folder):
    path = ROOT/local
    if not path.exists():
        path = ROOT.parent/folder/"tests.csv"
    with path.open(newline="") as file:
        it = csv.reader(file)
        next(it)
        for row in it:
            if row[0] == "1":
                yield list(map(int, row[1:]))


def receivers():
    data = {(y, d): (v, w) for y, d, v, w, *_ in table("pointer_table.csv", "654-pointer")}
    bounds = {(y, d): limits for y, d, *limits in table("enclosure_table.csv", "659-enclosure")}
    assert data.keys() == bounds.keys() and len(data) == 56
    result = []
    for y in range(431, 1132, 100):
        drive = []
        for d in range(-3, 4):
            D, W = data[y, d]
            lo, hi, a, b = [t*100000 for t in bounds[y, d]]
            assert lo <= D <= hi and a <= W <= b
            assert max(hi-D, D-lo, b-W, W-a) <= 150000
            assert max(abs(a-d*10**12), abs(b-d*10**12)) <= 1028000000
            assert abs(D/1e12-d) < .000651
            drive.append(cos(pi*(W/1e12)))
        minus = 2*(data[y, -1][0]/1e12+1)
        zero = 2*data[y, 0][0]/1e12
        result.append((minus, zero, drive))
    h = sqrt(2)/64
    scale = sin(h)/h
    return result, (2*(1-scale), 0., [cos(pi*scale*d) for d in range(-3, 4)])


class Reader:
    def __init__(self):
        self.u, self.v = 0., .026
        self.m = self.k20 = self.k16 = 0.

    def step(self, x):
        m, p, q, v = self.m, self.k20, self.k16, self.v
        t = min(1., max(0., (v-.019)/.016))
        a = .95+.046875*t*t*(3-2*t)
        self.m = a*m+(1-a)*x
        self.k20 = .96875*p+.03125*x
        self.k16 = .975*q+.025*x
        self.u = .99*self.u+.01*x
        self.v = .9995*v+.0005*self.u**2
        high = v > .026
        return (m-.125, p-.125, m-.0625, q-.0625,
                m-(.0625 if high else .09375), q-(.03125 if high else .09375))


class Bayesian:
    def __init__(self, spec):
        j, s, f = spec
        self.j, self.s, self.f = j/8192, s/4000, f/4000
        self.weights = (.25,)*4

    def step(self, d):
        a, b, c, e = self.weights
        if abs(a+c-2/3) <= 1e-12:
            raise ArithmeticError("Bayes cut", a+c)
        high = a+c > 2/3
        x, y = (2, 3) if d % 2 else (3, 2)
        a, b, c, e = a*x, b*y, c*x, e*y
        total = a+b+c+e
        j, s, f = self.j, self.s, self.f
        a, c = ((1-j)*a+j*c)/total, ((1-j)*c+j*a)/total
        b, e = ((1-j)*b+j*e)/total, ((1-j)*e+j*b)/total
        self.weights = ((1-s)*a+s*b, (1-s)*b+s*a, (1-f)*c+f*e, (1-f)*e+f*c)
        return high


def experiment(arm, seed, waves, linear):
    hits, expected = [0]*14, [0]*14
    lower, upper, differ = [0]*6, [0]*6, [0]*6
    near = nominal = 0
    flip, *hazards = ARMS[arm]
    dl, _, xl = linear
    for rate, law in product(range(2), repeat=2):
        rng = random.Random(seed)
        wave, straight = Reader(), Reader()
        match, frozen = Bayesian(ARMS[arm]), Bayesian(ARMS[1])
        for t in range(N):
            event, coin = rng.randrange(8192), rng.randrange(4000)
            if t:
                rate ^= int(event < flip)
                law ^= int(coin < hazards[rate])
            shift, zero, signal = waves[rng.randrange(8)]
            s = rng.randrange(3)-1
            d = s-NOISE[law][rng.randrange(40)]
            nominal += int((d > 0)-(d < 0) == s)
            change = (s == d+1)-(s == d) if d in (-1, 0) else 0
            wneg, wzero = (23, 38) if law == 0 else (32, 32)
            low, high = (6, 16) if law == 0 else (24, 4)
            delta = high-low

            cue = wave.v-.026
            if t and (abs(cue) <= 1e-12 or abs(abs(cue)-SPLIT) <= 1e-12
                      or abs(straight.v-.026) <= 1e-12):
                raise ArithmeticError("cue", arm, seed, t, cue, straight.v)
            close = t > 0 and abs(cue) <= SPLIT
            near += close
            # Both methods return the pre-update values even as they advance.
            wave_scores = wave.step(signal[d+3])
            linear_scores = straight.step(xl[d+3])
            for i in range(6):
                p = wave_scores[i]+shift
                q = wave_scores[i]+zero
                u = linear_scores[i]+dl
                v = linear_scores[i]
                if (abs(p) <= 2e-12 or abs(q) <= 2e-12 or abs(u) <= 2e-12 or abs(v) <= 2e-12):
                    raise ArithmeticError("decision", arm, seed, t, i, p, q, u, v)
                pn, pz, ln, lz = p > 0, q > 0, u > 0, v > 0
                expected[i] += delta*(pn+pz)
                expected[i+6] += delta*(ln+lz)
                differ[i] += wneg*(pn != ln)+wzero*(pz != lz)
                if change:
                    hits[i] += change*(pn if d else pz)
                    hits[i+6] += change*(ln if d else lz)

                bottom, top = -WIDTH, WIDTH
                if close and i >= 4:
                    gap = (i-3)/32
                    if cue > 0:
                        top += gap
                    else:
                        bottom -= gap
                if (abs(p-bottom) <= 2e-12 or abs(p-top) <= 2e-12 or
                        abs(q-bottom) <= 2e-12 or abs(q-top) <= 2e-12):
                    raise ArithmeticError("allowance", arm, seed, t, i, p, q)
                sure_low = (p < bottom)+(q < bottom)
                sure_high = (p > top)+(q > top)
                lower[i] += 40+low*sure_low+high*sure_high
                upper[i] += low*(2-sure_low-sure_high)+high*(2-sure_low-sure_high)

            for i, use in enumerate((match.step(d), frozen.step(d)), 12):
                expected[i] += delta*2*use
                hits[i] += change*use
    rows = []
    for i in range(14):
        weight = 4*N*70+expected[i]
        lo, hi = (lower[i], lower[i]+upper[i]) if i < 6 else (weight, weight)
        assert lo <= weight <= hi
        rows.append((arm, seed, i//6, i % 6, 4*N, nominal+hits[i], weight, lo, hi))
    return rows, [(arm, seed, i, value, near) for i, value in enumerate(differ)]


if __name__ == "__main__":
    streams = receivers()
    with ((ROOT/"tests.csv").open("w", newline="") as file,
          (ROOT/"controls.csv").open("w", newline="") as extra):
        tests, controls = (csv.writer(f, lineterminator="\n") for f in (file, extra))
        tests.writerow("arm seed sensor rule cases hits expected lower upper".split())
        controls.writerow("arm seed rule differ near".split())
        for arm, seed in product(ARMS, range(672201, 672249)):
            rows, comparisons = experiment(arm, seed, *streams)
            tests.writerows(rows)
            controls.writerows(comparisons)
            if seed % 8 == 0:
                print("672 arm", arm, "through", seed, flush=True)
