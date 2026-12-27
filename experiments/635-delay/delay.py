"""Shooting for a common released state at prescribed dimensionless targets."""

import csv
import importlib.util
from functools import lru_cache
from itertools import product
from math import atan2, pi, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"source632.py"
if not PATH.exists():
    PATH = ROOT.parent/"632-contrast"/"contrast.py"
SPEC = importlib.util.spec_from_file_location("direct", PATH)
DIRECT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(DIRECT)
OMEGA = sqrt(2)
GOALS = (8+8j, (35+43j*sqrt(3))/13, (12+59j)/13)


class Table:
    def __init__(self, rate):
        self.sim = DIRECT.Simulation(rate)

    @lru_cache(maxsize=None)
    def exposed(self, j, x):
        c, p, _, _ = self.sim.contact(1., 0., x/100, j/32, 0.)
        return c, p

    def free(self, c, p, gap):
        start = DIRECT.energy(c, p)
        if gap > 0:
            c, p = DIRECT.observer(c, p, gap, self.sim.rate)
        self.sim.balance(start-DIRECT.energy(c, p))
        return c, p

    @lru_cache(maxsize=None)
    def forward(self, j, s, y, d):
        h = j/32
        c, p = self.exposed(j, y-s)
        c, p = self.free(c, p, d-h)
        c, p, _, _ = self.sim.contact(c, p, y/100, h, pi/7)
        return -complex(p, OMEGA*(c-1))/(.02*h)

    def future(self, h, z, duration):
        c, p = 1-z.imag*.02*h/OMEGA, -z.real*.02*h
        if duration:
            c, p = self.free(c, p, duration)
            return -complex(p, OMEGA*(c-1))/(.02*h)
        return DIRECT.energy(c, p)

    def shoot(self, code, j, s):
        h, goal = j/32, GOALS[code]
        y = (abs(goal)**2-s*s)/(2*(goal.real-s))
        d = atan2(goal.imag, goal.real-y)/OMEGA
        initial = (y, d)

        def z(a, b):
            return self.forward(j, s, a, b)

        def derivative(da, db):
            return (8*(z(y+da, d+db)-z(y-da, d-db))
                    -(z(y+2*da, d+2*db)-z(y-2*da, d-2*db)))/.012

        for _ in range(25):
            point = z(y, d)
            err = goal-point
            a, b = derivative(.001, 0.), derivative(0., .001)
            det = (a.conjugate()*b).imag
            if abs(err) < 2e-12 or abs(det) < 1e-12:
                break
            dy = (err.conjugate()*b).imag/det
            dd = (a.conjugate()*err).imag/det
            for i in range(24):
                u, v = y+dy*2**-i, d+dd*2**-i
                if u > max(0., s)+.003 and u < 50 and h+.003 < v < 6:
                    if abs(goal-z(u, v)) < abs(err):
                        y, d = u, v
                        break
            else:
                break
        point = z(y, d)
        a, b = derivative(.001, 0.), derivative(0., .001)
        det = (a.conjugate()*b).imag
        inv = max(abs(q.real)+abs(q.imag) for q in (a, b))/abs(det)
        solved = int(abs(point-goal) < 1e-8)
        valid = int(bool(solved) and 4 <= y <= 12 and d >= h)
        main = (*initial, y, d, point.real, point.imag, det, inv,
                self.future(h, point, 0), solved, valid)
        changes = (z(y, d-.0001), z(y, d+.0001), z(y-.0001, d), z(y+.0001, d))
        gap = abs(self.future(h, goal, 3)-self.future(h, point, 3))
        return main, (*[abs(w-point) for w in changes], gap)


def run(rate):
    table = Table(rate)
    tests, controls = {}, {}
    for key in product(range(3), (1, 2, 4, 8, 16), (-1, 0, 1)):
        if key[0] == 2 and key[2] == 1:
            continue
        tests[key], controls[key] = table.shoot(*key)
        if not tests[key][-1]:
            print("Outside or unresolved", key, tests[key])
    print(rate, "energy error", table.sim.worst, flush=True)
    assert table.sim.worst < 1e-8
    return tests, controls


def save(file, names, low, fine):
    worst = max((abs(a-b), key, j) for key, values in low.items()
                for j, (a, b) in enumerate(zip(values, fine[key], strict=True)))
    print(file, "refinement", worst)
    assert len(fine) == 40 and worst[0] < 1e-6
    with (ROOT/file).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        labels = names.split()
        out.writerow(labels)
        for key, values in fine.items():
            cells = [v if name in {"solved", "valid"} else round(v*1e12)
                     for name, v in zip(labels[3:], values, strict=True)]
            out.writerow((*key, *cells))


if __name__ == "__main__":
    a, b = run(256)
    x, y = run(512)
    save("tests.csv", "code j s initialY initialD Y d real imag determinant inverse "
         "energy solved valid", a, x)
    save("controls.csv", "code j s early late low high future", b, y)
