"""Independent Cartesian replay by a symmetric sixth-order composition."""

import argparse
import csv
from cmath import rect
from functools import lru_cache
from itertools import product
from math import ceil, cos, hypot, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
CLOCK = pi*sqrt(.5)
WEIGHTS = (.7845136104775573, .23557321335935813, -1.177679984178871)
STAGES = (*WEIGHTS, 1-2*sum(WEIGHTS), *reversed(WEIGHTS))
STUDIES = {632: "632-contrast", 635: "635-delay", 636: "636-reference"}
SIGN = range(-1, 2)
WIDTH = [2**i for i in range(5)]


def charge(a, b):
    return (a.conjugate()*b).imag


def kinetic_plus_well(c, velocity):
    return .5*velocity**2+.25*(1-c**2)**2


def source_energy(v, speed):
    return abs(speed)**2/2+(16*abs(v)**2-1)**2/64


@lru_cache(None)
def propagate(rate, c, p, length, intensity=None, coupling=1, rest=False, broken=False):
    free = intensity is None
    n = max(1, ceil(rate*length))
    steps = tuple(length*w/n for w in STAGES)
    if free:
        before = kinetic_plus_well(c, p)
        for _ in range(n):
            for t in steps:
                c += t*p/2
                p += t*c*(1-c*c)
                c += t*p/2
        return c, p, 0., abs(kinetic_plus_well(c, p)-before)

    # A nonzero common phase and negative spin stress both symmetries.
    v = rect(sqrt(intensity), .913)
    q = 0j if rest else -1j*sqrt(1+16*intensity)*v
    actual = 2*coupling
    before = (kinetic_plus_well(c, p)+source_energy(v, q)
              +coupling*c*c*abs(v)**2)
    momentum = charge(v, q)
    for _ in range(n):
        for t in steps:
            half = t*.5
            c += half*p
            v += half*q
            zz = abs(v)**2
            p += t*c*(1-c*c-actual*zz)
            q += t*v*(1-16*zz-actual*(1. if broken else c*c))
            c += half*p
            v += half*q
    after = (kinetic_plus_well(c, p)+source_energy(v, q)
             +coupling*c*c*abs(v)**2)
    assert abs(charge(v, q)-momentum) < 1e-10
    return c, p, abs(v)**2, abs(before-after)


class Receiver:
    def __init__(self, rate):
        self.c = 1.
        self.p = self.time = self.error = 0.
        self.rate = rate

    @property
    def energy(self):
        return kinetic_plus_well(self.c, self.p)

    def step(self, end, *args):
        assert end >= self.time
        self.c, self.p, level, error = propagate(
            self.rate, self.c, self.p, end-self.time, *args)
        self.time = end
        self.error = max(self.error, error)
        return level

    def pulse(self, intensity, length, power=1, rest=False, broken=False):
        work = power*self.c**2*intensity
        out = self.step(self.time+length, intensity, power, rest, broken)
        return work, -power*self.c**2*out, out-intensity

    def flush(self):
        debit = -self.energy
        self.c = 1.
        self.p = 0.
        return debit


def signed(p, h):
    return -1 if p > h/100 else 1 if p < -h/100 else 0


def read_energy(e, h):
    a = cos(.2*sqrt(2))
    scale = 2*(h/100)**2
    if e < scale*((11+12*a)/2)**2:
        return 1
    if e > scale*((12+13*a)/2)**2:
        return -1
    return 0


def reconstruct(number, data, rate):
    rec = Receiver(rate)
    j = data["j"]
    h = j/(64 if number >= 6360 else 32)
    s = data["s"]
    if number in (6320, 6321):
        action = data.get("code", 0)
        y = data["y"]/100
        x = y-.01*s
        if action == 3:
            x = .16-y
        if action == 4:
            x += .01
        on, off, _ = rec.pulse(x, h, int(action != 1), action == 12)
        retained = rec.energy
        gap = CLOCK
        if action == 5:
            gap *= 2
        if 6 <= action <= 9:
            gap += (-1, 1, -4, 4)[action-6]*.0625
        rec.step(gap)
        debit = rec.flush() if action == 2 else 0.
        length = h*(1+(int(action == 11)-int(action == 10))*.05)
        added, removed, recoil = rec.pulse(y, length, 1, action == 12)
        numbers = {"velocity": -.5*rec.p/h, "novel": rec.energy/(h*h),
                   "observer": rec.energy}
        labels = {"direction": signed(rec.p, h), "change": int(rec.energy > (h/100)**2)}
        if number == 6320:
            numbers.update(position=(rec.c-1)/h**2, on1=on, off1=off, stored=retained,
                           on2=added, off2=removed, kick=recoil)
        else:
            rec.step(gap+length+3)
            numbers.update(reset=debit, later=rec.energy)
    elif number == 6350:
        y = data["Y"]*1e-14
        start = data["d"]*1e-12
        rec.pulse(y-s/100, h)
        rec.step(start)
        rec.pulse(y, h)
        real = -50*rec.p/h
        imag = 50*sqrt(2)*(1-rec.c)/h
        numbers = {"real": real, "imag": imag, "energy": rec.energy}
        code = data["code"]
        target_x = (8, 35/13, 12/13)[code]
        target_y = (8, 43*sqrt(3)/13, 59/13)[code]
        hit = hypot(real-target_x, imag-target_y) < 1e-8
        labels = {"solved": int(hit), "valid": int(hit and .04 <= y <= .12 and start >= h)}
    else:
        level = .12
        dt = 0.
        if number == 6360:
            dt = (-.1, -4/64, -2/64, -1/64, 0, 1/64, 2/64, 4/64, .1)[data["k"]+4]
        else:
            level *= (0, .99, 1.01, .95, 1.05)[data["code"]-1]
        i = data["site"]
        if i == 3:
            angle = sqrt(2)*.2
            y = (.005*s+.06*(cos(sqrt(2)*dt)
                             +cos(angle)*sin(sqrt(2)*abs(dt))/sin(angle)))
        else:
            y = .04*(1+i)
        rec.pulse(y-.01*s, h)
        rec.step(CLOCK+data["u5"]*.2)
        rec.pulse(y, h)
        rec.step(2*CLOCK+data["u5"]*.2+dt)
        pending = rec.energy
        work, paid, _ = rec.pulse(level, h)
        out = rec.energy
        radius = 50*hypot(rec.p, (1-rec.c**2)/sqrt(2))/h
        labels = {"answer": read_energy(out, h)}
        rec.step(rec.time+3.)
        numbers = {"Y": y*100, "score": radius, "before": pending, "on": work,
                   "off": paid, "energy": out, "later": rec.energy}
    return numbers, labels, rec.error


def inputs(src):
    number = src//10
    table = "controls" if src % 10 else "tests"
    path = HERE/(table+str(number)+".csv")
    if not path.exists():
        path = HERE.parent/STUDIES[number]/(table+".csv")
    schema = {
        6320: ("j y s", (WIDTH, range(4, 13), SIGN)),
        6321: ("code j y s", (range(1, 13), (2, 4), range(4, 13), SIGN)),
        6350: ("code j s", (range(3), WIDTH, SIGN)),
        6360: ("j s k u5 site", (WIDTH, SIGN, range(-4, 5), (-2, 0, 2), range(4))),
        6361: ("j s code u5 site", ((1, 4, 8), SIGN, range(1, 6), (-2, 0, 2), range(3)))}
    columns, ranges = schema[src]
    wanted = set(product(*ranges))
    if src == 6350:
        wanted.difference_update((2, j, 1) for j in WIDTH)
    with path.open(newline="") as f:
        values = [{k: int(v) for k, v in row.items()} for row in csv.DictReader(f)]
    for row in reversed(values):
        wanted.remove(tuple(row[k] for k in columns.split()))
        yield row
    assert not wanted


def differences(row, values, flags):
    errors = [name for name, expected in flags.items() if row[name] != expected]
    magnitude = max(abs(row[name]*1e-12-v) for name, v in values.items())
    return errors, magnitude


def regression(details):
    expected = {}
    maxima = [0.]*3
    for src in (6320, 6321, 6350, 6360, 6361):
        for row in inputs(src):
            key = src, row["j"]
            past, coarse, d1 = reconstruct(src, row, 48)
            out, labels, d2 = reconstruct(src, row, 96)
            wrong, gap = differences(row, out, labels)
            refinement = max(abs(v-past[k]) for k, v in out.items())
            drift = max(d1, d2)
            assert not wrong and labels == coarse, (src, row, wrong, coarse, labels)
            assert gap < 1e-7 and refinement < 1e-6 and drift < 1e-8, (
                src, row, gap, refinement, drift)
            if key == (6320, 1) and row["y"] == 4 and row["s"] == -1:
                assert differences(dict(row, direction=0), out, labels)[0] == ["direction"]
                altered = dict(row, velocity=row["velocity"]+100000000)
                assert differences(altered, out, labels)[1] > 9e-5
            count, votes = expected.get(key, (0, 0))
            expected[key] = count+1, votes+len(labels)
            maxima = list(map(max, maxima, (gap, refinement, drift)))
    if details:
        print("Independent maxima gap, refinement, drift", maxima, flush=True)
    return expected


def controls():
    for mode in range(7):
        for j in WIDTH:
            h = j/256
            score = correct = detected = spread = error = 0
            for y in (.045, .065, .085, .105, .115):
                decisions = set()
                first = [y+.01, y, y-.01]
                if mode == 5:
                    first = first[1:]+first[:1]
                for s, x in zip(SIGN, first):
                    rec = Receiver(96)
                    rec.pulse(x, h, int(mode != 3), broken=mode == 6)
                    rec.step(CLOCK+h if mode == 1 else CLOCK)
                    if mode == 4:
                        rec.flush()
                    rec.pulse(y, h, broken=mode == 6)
                    p = -rec.p if mode == 2 else rec.p
                    label = signed(p, h)
                    binary = rec.energy > (h/100)**2
                    decisions.add((label, binary))
                    score = max(score, abs(p+2*h*s*.01)/(2*h))
                    correct += label == s
                    detected += binary == (s != 0)
                    error = max(error, rec.error)
                spread += len(decisions)
            yield mode, j, correct, detected, spread, score, error


def entries(name, header):
    with (HERE/(name+".csv")).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        return [tuple(map(int, row)) for row in rows]


def verify(details):
    expected = regression(details)
    tests = entries("tests", "source j rows votes mismatch gap12 refine12 drift15")
    stress = entries("controls", "mode j right change distinct delta12 drift15")
    assert len(tests) == 20 and len(stress) == 35
    for row, key in zip(tests, sorted(expected), strict=True):
        assert row[:5] == (*key, *expected[key], 0)
        assert all(0 <= a <= b for a, b in zip(row[5:], (10**5, 10**6, 10**7)))
    for row, calculated in zip(stress, controls(), strict=True):
        assert row[:5] == calculated[:5], (row, calculated)
        assert 0 <= row[5] and abs(row[5]*1e-12-calculated[5]) < 1e-7
        assert 0 <= row[6]
        if row[0] != 6:
            assert calculated[6] < 1e-8 and row[6] <= 10**7
        else:
            assert abs(row[6]*1e-15-calculated[6]) < 1e-8
    if details:
        print("Held out at j=16", [r for r in stress if r[1] == 16])
    print("637 verified", sum(r[2] for r in tests), "prior rows and", len(stress),
          "intervention blocks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
