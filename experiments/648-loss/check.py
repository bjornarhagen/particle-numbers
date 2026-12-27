"""Independent delayed replay by extrapolation in exact energy coordinates."""

import argparse
import csv
import math
from collections import Counter
from itertools import product
from pathlib import Path

HOME = Path(__file__).resolve().parent
OMEGA = math.sqrt(2)
PERIOD = math.pi*math.sqrt(.5)
REFLECT = math.sqrt(2)/8
SCALE = 10**12


def advance(start, step, count, origin, amplitudes, width, loss):
    """Re-integrate all earlier blocks from their starts in triangular order.

    Each pair is z=−(C′+i(C²−1)/√2)/(2δh), b=b₁+i b₂.
    Only the newest block needs the two accumulated work integrals.
    """
    factor = OMEGA*width/50
    force_scale = 100/width
    last = len(start)-3

    def slope(state, position):
        if amplitudes is not None:
            wave = math.sin(2*math.pi*(position+origin)/(2*count))
            left = amplitudes[0]*wave
            right = amplitudes[1]*wave
        else:
            left = right = 0.
        rates = []
        incident = left
        for j in range(0, last+1, 2):
            z, b = state[j], state[j+1]
            c2 = 1-factor*z.imag
            c = math.sqrt(c2)
            drive = c*force_scale*(b.real*b.real+b.imag*b.imag)
            rates.append(1j*OMEGA*c*z+drive-loss*z.real)
            velocity = 2*(incident-c2*b)
            rates.append(velocity)
            # The next block receives only the second guide's departing slope.
            incident = 1j*(REFLECT*(velocity.imag-incident.imag)+right)
            right = 0.
        rates.append(2*z.real*complex(loss*z.real, drive))
        return rates

    def add(a, b, dt):
        return [x+dt*y for x, y in zip(a, b)]

    def midpoint(n):
        dt = step/n
        a, b = state, add(state, initial, dt)
        for k in range(1, n):
            a, b = b, add(a, slope(b, i+k/n), 2*dt)
        return add(a, slope(b, i+1), dt), b

    state = start
    for i in range(count):
        initial = slope(state, i)
        # Interpolate smoothed midpoint estimates at 1/n² to zero.
        p, q = midpoint(2)
        r, s = midpoint(4)
        u, v = midpoint(6)
        w, x = midpoint(8)
        state = [(-(a+b)/360 + 16*(c+d)/45 - 729*(e+f)/280 + 1024*(g+h)/315)/2
                 for a, b, c, d, e, f, g, h in zip(p, q, r, s, u, v, w, x)]
    return state


def train(rate, width, first, second, damping):
    amp = tuple(math.pi*math.sqrt(level/150)/width for level in (first, second))
    pulse_steps = rate//2
    gap_steps = math.ceil((PERIOD-width)*rate)
    snapshots = []
    current = [0j, 0j, 0j]
    for block in range(8):
        combined = snapshots+current
        snapshots += current[:2]
        for half in range(2):
            combined = advance(combined, width/rate, pulse_steps, half*pulse_steps,
                               amp, width, damping)
            if block >= 2:
                yield combined[-3], combined[-1]
        if block != 7:
            final = advance(combined, (PERIOD-width)/gap_steps, gap_steps, 0,
                            None, width, damping)
            current = final[-3:]


def impulses(x, y, damping):
    # Matrix exponential series for z′=i√2 z−γ Re(z), with real jumps.
    def rotate(z):
        term = z
        for k in range(1, 45):
            term = (1j*OMEGA*term-damping*term.real)*(PERIOD/k)
            z += term
        return z

    state = rotate(complex(x))+y
    strength = y
    for _ in range(6):
        prior = rotate(state)
        strength /= 32
        state = prior+strength
        yield abs(prior+strength/2)
        yield abs(state)


def label(squared, bias=0.):
    lower, upper = (.5+bias)**2, (1+bias)**2
    if squared in (lower, upper):
        return 9
    if squared > upper:
        return -1
    return int(squared > lower)


def verify_rows(mode, n, y, sign, rows, diagnostics, counts):
    x = y-sign
    gamma = mode/1000
    h = 1/n
    coarse, fine = (train(rate, h, x, y, gamma) for rate in (10, 20))
    points = product(range(1, 7), (1, 2))
    initial = None
    lost_later = False
    tally = counts.setdefault((mode, n), Counter())
    for key, rough, accurate, limit in zip(points, coarse, fine, impulses(x, y, gamma), strict=True):
        k, part = key
        raw = tuple(map(int, next(rows)))
        assert raw[:6] == (mode, n, y, sign, k, part) and len(raw) == 12
        prediction, value, vote, shifted, heat, work = raw[6:]
        old, prior = rough
        z, ledger = accurate
        squared = z.real**2+z.imag**2
        score = math.sqrt(squared)
        old_sq = old.real**2+old.imag**2
        assert vote == label(squared) == label(old_sq), (raw, score, abs(old))
        assert shifted == label(squared, .123) == label(old_sq, .123), (raw, score, abs(old))
        deltas = (abs(prediction/SCALE-limit), abs(value/SCALE-score),
                  max(abs(heat/SCALE-ledger.real), abs(work/SCALE-ledger.imag)),
                  abs(score-abs(old)), max(abs(ledger.real-prior.real), abs(ledger.imag-prior.imag)),
                  max(abs(squared+ledger.real-ledger.imag), abs(old_sq+prior.real-prior.imag),
                      abs((value/SCALE)**2+(heat-work)/SCALE)))
        assert deltas[0] < 1e-10 and max(deltas[1], deltas[3]) < 1e-6, (raw, deltas)
        assert max(deltas[2], deltas[4], deltas[5]) < 1e-5, (raw, deltas)
        diagnostics[:] = map(max, diagnostics, deltas)
        tally["worst"] = max(tally["worst"], abs(limit-score))
        if k == 1 and part == 1:
            tally["partial"] += vote == sign
            continue
        if k == 1:
            initial = score
            tally["first"] += vote == sign
        if not mode:
            assert abs(initial-abs(sign-y/32)) <= 38*h
            assert abs(score-initial) <= .0125+1.7*h
        lost_later |= label(initial**2) == sign and vote != sign
        tally["hits"] += vote == sign
        tally["safe"] += vote == sign and min(abs(score-.5), abs(score-1)) > .01
        if y == 4 and sign == -1 and part == 2 and k in (1, 2):
            tally["shift"+str(k)] = score-.123
    tally["lost"] += lost_later


def verify(details):
    maximum = [0.]*6
    counts = {}
    for name, modes in (("tests", [0]), ("controls", [1, 15, 30])):
        with (HOME/(name+".csv")).open(newline="") as source:
            rows = csv.reader(source)
            assert next(rows) == "m N Y s k part limit score answer shifted heat work".split()
            for key in product(modes, (512, 8192), (4, 7, 9, 12), (-1, 0, 1)):
                verify_rows(*key, rows, maximum, counts)
            assert next(rows, None) is None
    if details:
        print("Replay differences in limit, R, integrals, refinement R, integrals, balance", maximum)
        print("m N | partial first, completed first, lost later (of 12), "
              "correct, safe (of 132), max limit gap, shifted 4 decrease at echoes 1,2")
        for key, group in counts.items():
            print(*key, *(group[k] for k in ("partial", "first", "lost", "hits", "safe",
                                              "worst", "shift1", "shift2")))
    print("648 verified 96 trajectories with 1152 observations")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
