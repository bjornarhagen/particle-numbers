"""Keep the read reaction, move it later and challenge its phase."""

import csv
import importlib.util
import math
import random
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"source632.py"
if not FILE.exists():
    FILE = ROOT.parent/"632-contrast"/"contrast.py"
SPEC = importlib.util.spec_from_file_location("source632", FILE)
SOLVER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SOLVER)
H = 1/64
S = H/100
OMEGA = math.sqrt(2)
P = 2*math.pi/OMEGA
A = .95
LOSS = -math.log(A)/P
K = OMEGA*(1-A)*math.exp(3*LOSS*P/4)
LAWS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
UNIT = 10**12


def pointer_energy(state):
    m, v = state
    return (v*v+(2+LOSS**2)*m*m)/2


def travel(state, duration):
    m, v = state
    slope = (v+LOSS*m)/OMEGA
    co, si = math.cos(OMEGA*duration), math.sin(OMEGA*duration)
    factor = math.exp(-LOSS*duration)
    end = factor*(co*m+si*slope)
    velocity = factor*OMEGA*(co*slope-si*m)-LOSS*end
    result = end, velocity
    return result, pointer_energy(state)-pointer_energy(result)


def event(c, p, m, v, dc, dm):
    change = dc*(p+dc/2)+dm*(v+dm/2)
    return (c, p+dc), (m, v+dm), change


def record(c, p, m, v):
    W = (1-c)/(OMEGA*S)
    kick = -K*m*math.pi*math.sin(math.pi*W)/(OMEGA*S)
    after = event(c, p, m, v, kick, -K*math.cos(math.pi*W))
    return W, kick, *after


def classify(x):
    if abs(x) == .5:
        return 9
    return int(x > .5)-int(x < -.5)


class Device:
    def __init__(self, rate):
        self.solver = SOLVER.Simulation(rate)
        # The mistimed write magnifies errors in C twice through W and
        # its gradient. Refine the common preparation and incoming flight.
        self.preparation = SOLVER.Simulation(4*rate)

    @lru_cache(None)
    def fresh(self, y, d):
        c, p, *_ = self.preparation.contact(1., 0., (y-100*d)/10000, H, .77)
        c, p = self.approach((c, p), P/2-H)
        c, p, *_ = self.preparation.contact(c, p, y/10000, H, .29)
        self.solver.balance(self.preparation.worst)
        return c, p

    def free(self, state, duration):
        after = SOLVER.observer(*state, duration, self.solver.rate)
        self.solver.balance(SOLVER.energy(*after)-SOLVER.energy(*state))
        return after

    @lru_cache(None)
    def approach(self, init, time):
        # Center the repeated position updates to avoid adding the small
        # increments to 1 at every step. This is the same free RK4 flow.
        x, v = init[0]-1, init[1]
        n = math.ceil(time*self.preparation.rate)
        dt = time/n

        def force(x):
            return -x*(1+x)*(2+x)

        for _ in range(n):
            half = x+dt*v/2
            a, b = force(x), force(half)
            c = force(half+dt*dt*a/4)
            d = force(x+dt*v+dt*dt*b/2)
            x += dt*v+dt*dt*(a+b+c)/6
            v += dt*(a+2*b+2*c+d)/6
        final = x+1, v
        self.solver.balance(SOLVER.energy(*final)-SOLVER.energy(*init))
        return final

    def trial(self, mode, sign, pointer, init):
        if mode < 2:
            c, p = init
            m, v = pointer
            shift, raw = 7/16+m/2, -p/(2*S)
            dc, dm = -2*S*shift, -S*(c-1)
            first, sampled, read = event(c, p, m, v, dc, dm)
            value = -first[1]/(2*S)
            if mode == 0:
                first, sampled, undo = event(*first, *sampled, -dc, -dm)
                read += undo
            state = self.approach(first, P/4) if mode == 0 else self.free(first, P/4)
            at_write, q1 = travel(sampled, P/4)
            W, kick, receiver, post, work = record(*state, *at_write)
            final, q2 = travel(post, 3*P/4)
            heat = q1+q2
        else:
            tw = P/4+sign*{3: .001, 5: .01}.get(mode, 0.)
            tr = P/2+sign*(.001 if mode == 4 else 0.)
            approaching = self.approach(init, tw)
            at_write, q1 = travel(pointer, tw)
            W, kick, launched, post, work = record(*approaching, *at_write)
            c, p = self.free(launched, tr-tw)
            (m, v), q2 = travel(post, tr-tw)
            shift, raw = 7/16-math.sqrt(A)*m/2, p/(2*S)
            dm = 0. if mode == 6 else -S*math.sqrt(A)*(c-1)
            receiver, sampled, read = event(c, p, m, v, 2*S*shift, dm)
            value = receiver[1]/(2*S)
            final, q3 = travel(sampled, P-tr)
            heat = q1+q2+q3
        discarded = SOLVER.energy(*receiver)
        residual = (SOLVER.energy(*init)+pointer_energy(pointer)
                    +read+work-heat-pointer_energy(final)-discarded)
        self.solver.balance(residual)
        M, V = sampled
        result = (W, shift, raw, M, V+LOSS*M, kick, value, classify(value))
        return result, final, (read, work, heat, discarded)


def stream(which):
    rng = random.Random(653101)
    choices = [q for q, w in zip(range(-2, 3), LAWS[which]) for _ in range(w)]
    for step in range(1, 513):
        rng.randrange(100)
        y = 431+100*rng.randrange(8)
        s = rng.randrange(3)-1
        yield step, y, s, s-choices[rng.randrange(40)]


def run(rate):
    device = Device(rate)
    samples, totals = {}, {}
    for mode in range(7):
        for which in (0, 1):
            state = (0., 0.)
            arithmetic = peak = read = write = heat = discarded = incoming = 0.
            total = base = count = fixed = safe = differ = hits = 0
            for step, y, truth, chosen in stream(which):
                sign = 1 if step % 2 else -1
                for d in range(-3, 4):
                    init = device.fresh(y, d)
                    row, final, ledger = device.trial(mode, sign, state, init)
                    score, answer = row[-2:]
                    updated = A*arithmetic+(1-A)*(-1 if d % 2 else 1)
                    point = arithmetic if mode < 2 else updated
                    reference = classify(d+7/16+point/2)
                    samples[mode, which, step, y, d] = row
                    for s in range(-1, 2):
                        if abs(s-d) <= 2:
                            w = LAWS[which][s-d+2]
                            total += w
                            base += w*(s == classify(d))
                            count += w*(s == answer)
                            fixed += w*(s == reference)
                            differ += w*(reference != answer)
                            safe += w*(s == answer and abs(abs(score)-.5) > .01)
                    if d == chosen:
                        hits += answer == truth
                        peak = max(peak, abs(row[5]))
                        read += ledger[0]
                        write += ledger[1]
                        heat += ledger[2]
                        discarded += ledger[3]
                        incoming += SOLVER.energy(*init)
                        next_state = final, updated
                state, arithmetic = next_state
            end = pointer_energy(state)
            device.solver.balance(incoming+read+write-discarded-heat-end)
            totals[mode, which] = (total, base, fixed, count, safe, differ, hits,
                                   peak, read, write, heat, end, discarded)
    print("Rate", rate, "balance", device.solver.worst, flush=True)
    assert device.solver.worst < 1e-7
    return samples, totals


def compare(coarse, fine, numbers):
    largest = (0.,)
    for key, row in fine.items():
        before = coarse[key]
        for k in range(len(row)):
            if k in numbers:
                largest = max(largest, (abs(before[k]-row[k]), key, k))
            else:
                assert before[k] == row[k], (key, before, row)
    print("Max refinement", largest)
    assert largest[0] < 1e-6


def selected():
    for side in (0, 1):
        for n, y, s, d in stream(side):
            if n in (1, 2, 4, 8, 16) or n % 32 == 0:
                yield side, n, y, d


def save(name, header, rows):
    with (ROOT/(name+".csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    low, first = run(256)
    high, second = run(512)
    compare(low, high, range(7))
    compare(first, second, range(7, 13))
    print("Max read movement with reaction", max(
        abs(row[6]-high[(6, *key[1:])][6]) for key, row in high.items() if key[0] == 2))
    tests = []
    for mode in range(7):
        for tail in selected():
            row = high[(mode, *tail)]
            tests.append((mode, *tail, *(round(x*UNIT) for x in row[:7]), row[-1]))
    controls = [(*key, *values[:7], *(round(x*UNIT) for x in values[7:]))
                for key, values in second.items()]
    assert len(tests) == 294 and len(controls) == 14
    save("tests", "mode start step y d W shift read M B kick score answer", tests)
    save("controls", "mode start total base arithmetic pointer safe differ hits maxKick "
         "readWork writeWork heat final discarded", controls)
