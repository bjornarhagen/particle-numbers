"""Taylor launch replay and free motion by inversion of elapsed angle."""

import argparse
import cmath
import csv
import importlib.util
import math
import random
from functools import lru_cache
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILE = HERE/"replay632.py"
if not FILE.exists():
    FILE = HERE.parent/"632-contrast"/"check.py"
SPEC = importlib.util.spec_from_file_location("replay632", FILE)
SOLVER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SOLVER)
T = math.pi*math.sqrt(.5)
W = math.sqrt(2)
GAIN = 19/20
S = 1/6400
LOSS = math.log(20/19)/(2*T)
SAMPLE = set([1, 2, 4, 8, 16]+list(range(32, 513, 32)))
WEIGHTS = ((6, 16, 1, 0, 0), (24, 4, 4, 0, 0))


def quadrature(n):
    # Gauss-Legendre nodes and weights on [0,1].
    nodes = []
    for i in range(n):
        x = math.cos(math.pi*(i+.75)/(n+.5))
        for _ in range(10):
            a, b = 1., x
            for k in range(2, n+1):
                a, b = b, ((2*k-1)*x*b-(k-1)*a)/k
            deriv = n*(a-x*b)/(1-x*x)
            if abs(b) < 1e-14:
                break
            x -= b/deriv
        assert abs(b) < 1e-13
        nodes.append(((1+x)/2, 1/((1-x*x)*deriv*deriv)))
    assert abs(sum(weight for _, weight in nodes)-1) < 1e-13
    return tuple(nodes)


def receiver(c, p):
    return .5*p*p+.25*(c*c-1)**2


def pointer(z):
    return .5*((W*z.imag-LOSS*z.real)**2+(2+LOSS**2)*z.real**2)


def gain(seconds):
    return cmath.exp(complex(-LOSS, -W)*seconds)


def kick(p, delta):
    return .5*((p+delta)**2-p*p)


def label(x):
    return 9 if x in (-.5, .5) else -1 if x < -.5 else int(x > .5)


class Replay(SOLVER.Replay):
    def __init__(self, rate):
        super().__init__(rate)
        self.nodes = quadrature(8 if rate == 8 else 12)
        self.peak = 0.

    @lru_cache(None)
    def prepare(self, y, d):
        c, p, *_ = self.meet(1., 0., 1/64, y/100-d, 0, True)
        before = receiver(c, p)
        c, p, _ = SOLVER.advance(c, p, T-1/64, self.rate)
        self.check(before-receiver(c, p))
        c, p, *_ = self.meet(c, p, 1/64, y/100, 0, False)
        return c, p

    @lru_cache(maxsize=8192)
    def free(self, c, p, time):
        # p+i(C²−1)/√2 rotates at angular velocity √2 C. Invert
        # the time integral along its circle, taking the positive branch.
        z = complex(p, (c*c-1)/W)
        self.peak = max(self.peak, W*abs(z))
        assert W*abs(z) < 1 and c > 0
        target = angle = W*time
        for _ in range(8):
            elapsed = 0.
            for u, weight in self.nodes:
                theta = angle*u
                y = p*math.sin(theta)+z.imag*math.cos(theta)
                elapsed += weight/math.sqrt(1+W*y)
            current = z*cmath.exp(1j*angle)
            position = math.sqrt(1+W*current.imag)
            difference = target-angle*elapsed
            if abs(difference) < 2e-14:
                break
            angle += position*difference
        assert abs(difference) < 2e-14
        self.check(receiver(position, current.real)-receiver(c, p))
        return position, current.real

    def step(self, mode, index, z, fresh):
        c, p = fresh
        direction = (-1)**index
        # Store z=M+i(M′+λM)/√2 at release. Compute all positions
        # from the superposition of its free path and earlier impulses.
        if mode in (0, 1):
            shifted = 7/16+z.real/2
            raw = -p/(2*S)
            impulse = -2*S*shifted
            answer = -(p+impulse)/(2*S)
            mz = -1j*S*(c-1)/W if mode else 0j
            paid = kick(p, impulse) if mode else 0.
            spent = pointer(z+mz)-pointer(z)
            measured = z+mz
            to_write = T/2
            c, p = self.free(c, p+impulse if mode else p, to_write)
            initial = measured*gain(to_write)
        else:
            to_write = T/2+direction*{3: 1/1000, 5: 1/100}.get(mode, 0.)
            to_read = T+direction*(1/1000 if mode == 4 else 0.)
            c, p = self.free(c, p, to_write)
            initial = z*gain(to_write)

        mark = (1-c)/(W*S)
        scale = (1-GAIN)*GAIN**(-.75)
        feedback = -math.pi*scale*initial.real*math.sin(math.pi*mark)/S
        transfer = -1j*scale*math.cos(math.pi*mark)
        drive = kick(p, feedback)
        motion = pointer(initial+transfer)-pointer(initial)
        p += feedback
        if mode in (0, 1):
            final = GAIN*measured+gain(2*T-to_write)*transfer
        else:
            c, p = self.free(c, p, to_read-to_write)
            start = z*gain(to_read)+gain(to_read-to_write)*transfer
            shifted = 7/16-math.sqrt(GAIN)*start.real/2
            raw = p/(2*S)
            impulse = 2*S*shifted
            answer = (p+impulse)/(2*S)
            mz = -1j*S*math.sqrt(GAIN)*(c-1)/W if mode != 6 else 0j
            measured = start+mz
            paid = kick(p, impulse)
            spent = pointer(measured)-pointer(start)
            p += impulse
            final = GAIN*z+gain(2*T-to_write)*transfer+gain(2*T-to_read)*mz
            if mode in (2, 6):
                old_m, old_b = z.real, -W*z.imag/math.sqrt(GAIN)
                target = GAIN*old_m+(1-GAIN)*math.cos(math.pi*mark)
                assert abs(target+math.sqrt(GAIN)*measured.real) < 1e-12
                assert abs(GAIN*old_b+W*mz.imag-W*measured.imag) < 1e-12
                predicted = math.pi*(1-GAIN)*old_b*math.sin(math.pi*mark)/(W*S)
                assert abs(predicted-feedback) < 1e-11
        heat = pointer(z)+spent+motion-pointer(final)
        assert heat >= -1e-12
        discarded = receiver(c, p)
        self.check(discarded-receiver(*fresh)-paid-drive)
        row = (mark, shifted, raw, measured.real, W*measured.imag, feedback, answer)
        return row, final, (paid+spent, motion+drive, heat, discarded)


def draws(side):
    rng = random.Random(653101)
    limits = ((1, 17, 23, 39), (4, 8, 32, 36))[side]
    for _ in range(512):
        rng.randrange(100)
        y = 431+100*rng.randrange(8)
        s = rng.randrange(3)-1
        quantile = rng.randrange(40)
        yield y, s, s+2-sum(quantile >= cut for cut in limits)


def verify_paths(details):
    low, high = Replay(8), Replay(16)
    samples, overall = [], []
    errors = [0., 0.]
    ref = {}
    movement = common = 0.
    for mode, side in product(range(7), range(2)):
        keys = (mode, side)
        first = second = 0j
        ideal = peak = 0.
        incoming = 0.
        totals = [0]*7
        sums = [[0.]*4 for _ in (0, 1)]
        for i, (y, s, d_actual) in enumerate(draws(side)):
            for d in range(-3, 4):
                rough = low.step(mode, i, first, low.prepare(y, d))
                fine = high.step(mode, i, second, high.prepare(y, d))
                change = max(abs(a-b) for a, b in zip(rough[0], fine[0]))
                errors[0] = max(errors[0], change)
                score = fine[0][-1]
                for noise in (-.01, 0., .01):
                    assert label(rough[0][-1]+noise) == label(score+noise), (keys, i, d, change)
                if mode == 2:
                    ref[side, i, d] = fine[0]
                elif mode == 6:
                    full = ref[side, i, d]
                    common = max(common, abs(full[3]-fine[0][3]))
                    movement = max(movement, abs(full[-1]-score))
                following = (19*ideal+math.cos(math.pi*d))/20
                exact = d+.4375+(ideal if mode < 2 else following)/2
                for truth in (-1, 0, 1):
                    mass = WEIGHTS[side][abs(truth-d)]
                    robust = label(score-.01) == label(score+.01) == truth
                    values = (True, label(d) == truth, label(exact) == truth,
                              label(score) == truth, robust, label(score) != label(exact))
                    for n, success in enumerate(values):
                        totals[n] += mass*success
                if d == d_actual:
                    next_first, next_second, next_ideal = rough[1], fine[1], following
                    totals[6] += label(score) == s
                    peak = max(peak, abs(fine[0][5]))
                    incoming += receiver(*high.prepare(y, d))
                    for ledger, output in zip(sums, (rough, fine)):
                        for n, change in enumerate(output[2]):
                            ledger[n] += change
                    if i+1 in SAMPLE:
                        samples.append(((*keys, i+1, y, d), fine[0], label(score)))
            first, second, ideal = next_first, next_second, next_ideal
        assert totals[0] == 61440
        errors[1] = max(errors[1], abs(pointer(first)-pointer(second)),
                        *(abs(a-b) for a, b in zip(*sums)))
        read, write, heat, discard = sums[1]
        assert abs(incoming+read+write-heat-discard-pointer(second)) < 1e-7
        overall.append(((*keys, *totals), (peak, read, write, heat, pointer(second), discard)))
        if details:
            print(keys, totals, "peak", peak)
    residual = max(low.energy, low.angular, high.energy, high.angular)
    assert common < 1e-12 and residual < 1e-7 and max(errors) < 1e-6, (common, residual, errors)
    if details:
        print("Refinement state and totals, invariants, max √2|V|", errors, residual, high.peak)
        print("Max difference under read reaction in M and score", common, movement)
    return samples, overall


def data(name, header):
    with (HERE/(name+".csv")).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        for row in rows:
            assert len(row) == len(header.split())
            yield tuple(map(int, row))


def check(details):
    samples, overall = verify_paths(details)
    assert len(samples) == 294 and len(overall) == 14
    tests = data("tests", "mode start step y d W shift read M B kick score answer")
    controls = data("controls", "mode start total base arithmetic pointer safe differ hits maxKick "
                    "readWork writeWork heat final discarded")
    gap = 0.
    for (key, values, answer), row in zip(samples, tests, strict=True):
        assert row[:5] == key and row[-1] == answer, (row, values)
        gap = max(gap, *(abs(v-x*1e-12) for v, x in zip(values, row[5:-1], strict=True)))
    for (key, values), row in zip(overall, controls, strict=True):
        assert row[:9] == key, (row, key)
        gap = max(gap, *(abs(v-x*1e-12) for v, x in zip(values, row[9:], strict=True)))
    assert gap < 1e-6, gap
    if details:
        print("Max saved difference", gap)
    print("657 verified 294 snapshots and 14 path summaries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
