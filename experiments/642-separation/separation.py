"""Reciprocal receiver against externally forced alternatives, RK4."""

import csv
import importlib.util
import math
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT / "source632.py"
if not PATH.exists():
    PATH = ROOT.parent / "632-contrast" / "contrast.py"
SPEC = importlib.util.spec_from_file_location("source632", PATH)
SOURCE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SOURCE)
T = math.pi/math.sqrt(2)
LENGTHS = (1, 2, 4, 8, 16)


def driven(solver, state, time, z, mode):
    a, b = int(mode in (1, 2)), int(mode in (1, 3))
    k = 1+b*z

    def energy(x, p):
        return p*p/2+x*(2*z+x*(k+a*x*(1+x/4)))

    def force(x):
        return -2*z-x*(2*k+a*x*(3+x))

    count = math.ceil(time*solver.rate)
    dt = time/count
    x, p = state
    before = energy(x, p)
    for _ in range(count):
        u1, v1 = p, force(x)
        u2, v2 = p+dt*v1/2, force(x+dt*u1/2)
        u3, v3 = p+dt*v2/2, force(x+dt*u2/2)
        u4, v4 = p+dt*v3, force(x+dt*u3)
        x += dt*(u1+2*u2+2*u3+u4)/6
        p += dt*(v1+2*v2+2*v3+v4)/6
    solver.balance(energy(x, p)-before)
    return x, p


def release(solver, mode, h, x, y, advance=0.):
    if mode == 0:
        c, p = solver.contact(1., 0., x, h, .23)[:2]
        stored = SOURCE.energy(c, p)
        c, p = SOURCE.observer(c, p, T-h, solver.rate)
        solver.balance(stored-SOURCE.energy(c, p))
        c, p = solver.contact(c, p, y, h, -.74)[:2]
        return p, SOURCE.energy(c, p)
    spacing = T+(.16 if mode == 5 else -advance)*h
    point = driven(solver, (0., 0.), h, x, mode)
    point = driven(solver, point, spacing-h, 0., mode)
    u, p = driven(solver, point, h, y, mode)
    return p, p*p/2+(u+u*u/2 if mode <= 2 else u)**2


def run(rate):
    solver = SOURCE.Simulation(rate)
    repeated = {}
    for j, level, mode in product(LENGTHS, (3, 4, 5, 10, 11, 12), range(6)):
        h = j/32
        p, e = release(solver, mode, h, level/100, level/100)
        score = e/h**4
        repeated[j, level, mode] = p, score, int(score > 16*.08**4)

    crossed = {}
    for j, i, mode in product(LENGTHS, range(3), range(7)):
        h = j/32
        xs = (3+i)/100, (10+i)/100
        ys = (3.5+i)/100, (9.5+i)/100
        alpha = 4*sum(xs)*(ys[1]-ys[0])
        beta = (1-math.sqrt(1-4*alpha))/2
        speeds = [release(solver, mode, h, x, y, beta if mode == 6 and y == ys[1] else 0.)[0]
                  for x, y in product(xs, ys)]
        a, b, c, d = speeds
        score = ((d-c)-(b-a))/h**3
        threshold = 4*(xs[1]**2-xs[0]**2)*(ys[1]-ys[0])
        crossed[j, i, mode] = (*speeds, score, int(score > threshold))
    print(rate, "worst balance", solver.worst)
    assert solver.worst < 1e-8
    return repeated, crossed


def fifth(rows, j, i):
    return (rows[j, i, 0][-2]-rows[j, i, 1][-2])*(32/j)**2


def main():
    coarse, fine = run(384), run(768)
    change = max((abs(fifth(coarse[1], j, i)-fifth(fine[1], j, i)), j, i)
                 for j, i in product(LENGTHS, range(3)))
    print("fifth refinement", change)
    assert change[0] < 1e-5
    names = ("tests.csv", "controls.csv")
    headers = ("j Z100 mode velocity scaledEnergy high",
               "j i mode p00 p01 p10 p11 cubic exceeds")
    for name, header, low, high in zip(names, headers, coarse, fine, strict=True):
        velocity = max((abs(a-b), key) for key in low for a, b in
                       zip(low[key][:-2], high[key][:-2], strict=True))
        score = max((abs(low[key][-2]-high[key][-2]), key) for key in low)
        print(name, len(low), "velocity refinement", velocity, "score refinement", score)
        assert velocity[0] < 1e-10 and score[0] < 1e-7
        with (ROOT/name).open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header.split())
            for key, values in high.items():
                assert values[-1] == low[key][-1]
                writer.writerow((*key, *(round(v*1e15) for v in values[:-2]),
                                 round(values[-2]*1e12), values[-1]))


if __name__ == "__main__":
    main()
