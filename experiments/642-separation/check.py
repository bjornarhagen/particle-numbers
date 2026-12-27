"""Taylor replay in intensity variables and exact forced harmonic arcs."""

import argparse
import csv
import importlib.util
import math
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT / "replay632.py"
if not PATH.exists():
    PATH = ROOT.parent / "632-contrast" / "check.py"
SPEC = importlib.util.spec_from_file_location("replay632", PATH)
REPLAY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(REPLAY)
OMEGA = math.sqrt(2)
HALF = math.pi/OMEGA
LEVEL_CUT = (.16)**4
LENGTHS = [2**k for k in range(5)]


def asymptotes(i):
    total = .13+.02*i
    return 8*.07*.06*total, -4*.07*.06*(1+8*total)/3


class Replay(REPLAY.Replay):
    def driven(self, mode, x, p, length, z):
        coupled = z if mode in (1, 3) else 0.
        nonlinear = mode in (1, 2)

        def conserved(x, p):
            base = (x*(1+x/2))**2 if nonlinear else x*x
            return p*p/2+base+2*z*x+coupled*x*x

        before = conserved(x, p)
        if nonlinear:
            nsteps = math.ceil(length*self.rate)
            dt = length/nsteps
            for _ in range(nsteps):
                u, v, squared = [x], [p], []
                for n in range(REPLAY.ORDER):
                    squared.append(REPLAY.coeff(u, u, n))
                    rhs = (-2*(1+coupled)*u[n]-3*squared[n]
                           -REPLAY.coeff(u, squared, n)-(0 if n else 2*z))
                    v.append(rhs/(n+1))
                    u.append(v[n]/(n+1))
                x = REPLAY.evaluate(u, dt)
                p = REPLAY.evaluate(v, dt)
        else:
            omega = math.sqrt(2+2*coupled)
            center = -z/(1+coupled)
            c, s = math.cos(omega*length), math.sin(omega*length)
            x, p = (center+(x-center)*c+p*s/omega, p*c-omega*(x-center)*s)
        self.check(conserved(x, p)-before)
        return x, p

    def pair(self, mode, h, first, second, shift=0.):
        if not mode:
            c, p = self.meet(1., 0., h, first, 0, True)[:2]
            initial = REPLAY.free(c, p)
            c, p, _ = REPLAY.advance(c, p, HALF-h, self.rate)
            self.check(initial-REPLAY.free(c, p))
            c, p = self.meet(c, p, h, second, 0, False)[:2]
            return p, REPLAY.free(c, p)
        gap = HALF-(.84 if mode == 5 else 1+shift)*h
        x = p = 0.
        for t, level in ((h, first), (gap, 0.), (h, second)):
            x, p = self.driven(mode, x, p, t, level/100)
        return p, (REPLAY.free(1+x, p) if mode in (1, 2) else x*x+p*p/2)

    def compute(self, key, crossed):
        j, i, mode = key
        h = j/32
        if not crossed:
            p, e = self.pair(mode, h, i, i)
            return p, e/h**4, int(e > (.16*h)**4)
        aim, _ = asymptotes(i)
        beta = .5-math.sqrt(.25-aim/(2*.07))
        speeds = [self.pair(mode, h, 3+i+7*u, 3.5+i+6*v,
                            beta*v if mode == 6 else 0.)[0]
                  for u, v in product(range(2), repeat=2)]
        score = mixed(speeds, h)
        return *speeds, score, int(score > aim/2)


def mixed(speeds, h):
    a, b, c, d = speeds
    return math.fsum((a, -b, -c, d))/h**3


def read(crossed):
    if crossed:
        name = "controls.csv"
        fields = "j i mode p00 p01 p10 p11 cubic exceeds"
        keys = product(LENGTHS, range(3), range(7))
    else:
        name = "tests.csv"
        fields = "j Z100 mode velocity scaledEnergy high"
        keys = product(LENGTHS, [3, 4, 5, 10, 11, 12], range(6))
    result = {}
    with (ROOT/name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == fields.split()
        for key, row in zip(keys, rows, strict=True):
            assert len(row) == len(fields.split())
            assert tuple(map(int, row[:3])) == key
            speeds = tuple(int(p)/1e15 for p in row[3:-2])
            score, flag = int(row[-2])/1e12, int(row[-1])
            if crossed:
                assert abs(mixed(speeds, key[0]/32)-score) < 1e-7
                assert flag == int(score > asymptotes(key[1])[0]/2)
            else:
                assert flag == int(score > LEVEL_CUT)
            result[key] = (*speeds, score, flag)
    return result


def fifth(rows, j, i):
    a, b = (rows[j, i, mode][-2] for mode in (0, 1))
    return (a-b)/(j/32)**2


def compare(a, b, crossed):
    velocity = max(abs(x-y) for k in a for x, y in zip(a[k][:-2], b[k][:-2], strict=True))
    score = max(abs(a[k][-2]-b[k][-2]) for k in a)
    last = max((abs(fifth(a, j, i)-fifth(b, j, i))
                for j, i in product(LENGTHS, range(3))), default=0.) if crossed else 0.
    assert velocity < 1e-10 and score < 1e-7 and last < 1e-5
    assert all(a[k][-1] == b[k][-1] for k in a)
    return velocity, score, last


def report(rows, crossed):
    for j in LENGTHS:
        if crossed:
            for i in range(3):
                print("cross", j, i, "targets", asymptotes(i),
                      [rows[j, i, m][-2] for m in range(7)], fifth(rows, j, i))
        else:
            counts = []
            for m in range(6):
                hits = [abs(score-LEVEL_CUT) for (q, z, k), (_, score, bit) in rows.items()
                        if (q, k) == (j, m) and bit == (z >= 10)]
                counts.append((len(hits), sum(v > .0001 for v in hits)))
            print("repeat", j, "hits and robust", counts)


def verify(details):
    solvers = Replay(8), Replay(16)
    for crossed in (False, True):
        saved = read(crossed)
        low, high = ({key: solver.compute(key, crossed) for key in reversed(saved)}
                     for solver in solvers)
        print(len(saved), "refinement", compare(low, high, crossed),
              "replay", compare(high, saved, crossed))
        if details:
            report(saved, crossed)
    worst = max(max(solver.angular, solver.energy) for solver in solvers)
    assert worst < 1e-8
    print("642 verified 180 repeat and 105 crossed tests, worst balance", worst)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
