"""Replay via scalar memory updates and fresh probabilities from the two moving cuts."""

import argparse
import csv
import math
import random
from pathlib import Path


HERE = Path(__file__).resolve().parent
SCALE = 10**12
NOISE = ([0]+[1]*16+[2]*6+[3]*16+[4], [0]*4+[1]*4+[2]*24+[3]*4+[4]*4)


def table(alias, directory):
    filename = HERE/alias
    if not filename.exists():
        filename = HERE.parent/directory/"tests.csv"
    with filename.open(newline="") as stream:
        return {(int(row["y"]), int(row["d"])): row for row in csv.DictReader(stream)
                if row["j"] == "1"}


def measurements():
    certified = table("enclosure_table.csv", "659-enclosure")
    saved = table("pointer_table.csv", "654-pointer")
    data = {}
    for level in range(431, 1132, 100):
        for d in range(-3, 4):
            key = level, d
            D, W = [int(saved[key][field])/SCALE for field in ("D", "W")]
            for value, field in ((D, "D"), (W, "W")):
                center = int(certified[key][field+"lo"])+1
                assert center+1 == int(certified[key][field+"hi"])
                assert abs(center*1e-7-value) < 1e-7
            # Independently solve the linear receiver by propagation.
            omega = math.sqrt(2.)
            c, p = 0., 0.
            for duration, level_in in ((1/64, level/100-d),
                                       (math.pi/omega-1/64, 0), (1/64, level/100)):
                equilibrium = -.01*level_in
                sine, cosine = math.sin(omega*duration), math.cos(omega*duration)
                c, p = (equilibrium+(c-equilibrium)*cosine+sine*p/omega,
                        cosine*p-omega*sine*(c-equilibrium))
            linear = -p*3200
            assert abs(linear-d) < .000651
            parity = 1-2*(d % 2)
            data[key] = (D, linear, parity*math.cos(math.pi*(W-d)),
                         parity*math.cos(math.pi*(W-d+.01)), W/3.01,
                         parity*math.cos(math.pi*(linear-d)), parity)
    return data


def records(seed, j):
    source = random.Random(seed)

    def draw(n):
        while True:
            k = source.getrandbits(n.bit_length())
            if k < n:
                return k

    words = [(draw(2048), draw(1000), 431+100*draw(8), draw(3)-1, draw(40))
             for _ in range(4096)]
    for path in range(4):
        law, fast = divmod(path, 2)
        for i, (flip_rate, flip_law, y, s, value) in enumerate(words):
            if i > 0:
                if flip_rate < j:
                    fast = 1-fast
                if flip_law < 2+198*fast:
                    law = 1-law
            yield i, law, y, s, s+2-NOISE[law][value]


def gain(v):
    z = max(-1., min(1., 100*v-4))
    return .89375+.046875*z*(3-z*z)


def update(k, m, u, v, x):
    retained = gain(v)
    if k == 6:
        retained = 1.7875-retained
    elif k in (3, 8):
        retained = 79/80
    elif k == 4:
        retained = 4/5
    elif k == 5:
        retained = 143/160
    w = (19*u+x)/20
    new_m = retained*m+x*(1-retained if k == 7 else 1/80)
    new_v = (499*v+w*w)/500
    if k == 11 or k == 12:
        steps = 2**(8 if k == 11 else 12)
        new_v = int(steps*new_v+.5)/steps
    return new_m, w, new_v


def score_terms(law, changed):
    # Baseline and high have identical votes outside d=-1,0.
    low, high = (6, 16) if law == 0 else (24, 4)
    return high if changed else low


def calc(seed, j, data):
    tally = [[0, 0, 0, 0, 0, 1.] for _ in range(14)]
    pairs = [0, 0, 0]
    peak = 0.
    shuffled = 0
    loss = [0., 0., 0.]
    work = final = 0.
    for i, law, y, truth, observed in records(seed, j):
        if i == 0:
            states = [(0., 0., 1/25)]*14
        weights = (23, 38) if law == 0 else (32, 32)
        cuts = tuple((d+.5-data[y, d][0])*2-.875 for d in (-1, 0))
        if i:
            first, last = earlier
            peak = max(peak, (last-first)/2 if first < last else (first-last)/2)
            pairs[0] += 40
            pairs[1] += 40
            for cut, frequency in zip(cuts, weights):
                pairs[0] += score_terms(law, first > cut)
                pairs[1] += score_terms(law, last > cut)
                pairs[2] += frequency*((first > cut) != (last > cut))
        D, linear, x, biased, signed, driven, exact = data[y, observed]
        arithmetic = states[0][0] > .125

        for k, row in enumerate(tally):
            m, u, v = states[k]
            signal = m
            write = x
            moving = cuts
            if k == 0:
                write = exact
                moving = (.125, .125)
            elif k == 2:
                write = driven
                moving = (.125-2*(1+data[y, -1][1]), .125)
            elif k == 8:
                signal /= 80*(1-gain(v))
            elif k == 9:
                signal = 0.
            elif k == 10:
                write = biased
            elif k == 13:
                write = signed
            assert abs(signal) <= 1.0000001
            row[1] += 40
            row[2] += 40
            row[3] += 40
            decision = (observed > 0)-(observed < 0)
            if k == 1:
                shuffled += 80
            for d, frequency, cut in zip((-1, 0), weights, moving):
                high = signal > cut
                if observed == d:
                    decision = d+high
                votes = score_terms(law, high)
                separation = abs(signal-cut)/2
                row[1] += votes
                if separation > 2e-6:
                    row[2] += votes
                if separation > .01:
                    row[3] += votes
                row[4] += (high != arithmetic)*frequency
                row[5] = min(row[5], separation)
                if k == 1:
                    shuffled += (20 if high else 30)
            row[0] += decision == truth
            states[k] = update(k, m, u, v, write)
            if k == 1:
                earlier = (.8*m+x/80, 79*m/80+x/80)
                for t, (z, a, next_z) in enumerate(zip((m, u, v),
                                                         (gain(v), .95, .998), states[k])):
                    loss[t] += z*z*(1-a*a)
                    work += (next_z+a*z)*(next_z-a*z)
                if i == 4095:
                    final += sum(val**2 for val in states[k])
    assert abs(.0064+work-sum(loss)-final) < 1e-8
    return tally, pairs, [peak, *loss, work, final], shuffled


def main(details):
    with (HERE/"tests.csv").open(newline="") as a, (HERE/"controls.csv").open(newline="") as b:
        tests, controls = csv.reader(a), csv.reader(b)
        assert next(tests) == "j seed mode cases hits expected tight safe differ margin".split()
        assert next(controls) == "j seed low high differ peak mLoss uLoss vLoss work final".split()
        data = measurements()
        margin = probe = energy = 0.
        for dwell in (1, 16):
            for seed in range(667201, 667205):
                tally, pairs, floats, shuffled = calc(seed, dwell, data)
                for k, row in enumerate(tally):
                    given = list(map(int, next(tests)))
                    assert given[:-1] == [dwell, seed, k, 16384, *row[:5]], (given, row)
                    margin = max(margin, abs(row[-1]-given[-1]/SCALE))
                values = list(map(int, next(controls)))
                assert values[:5] == [dwell, seed, *pairs] and len(values) == 11
                probe = max(probe, abs(floats[0]-values[5]/SCALE))
                energy = max(energy, *(abs(x-y/SCALE) for x, y in zip(floats[1:], values[6:])))
                if details:
                    print(dwell, seed, "shuffled / 3932160", shuffled)
        assert next(tests, None) is None and next(controls, None) is None
    assert max(probe, margin) < 1e-9 and energy < 1e-7
    print("668 verified 112 tests and 8 controls. Max differences", margin, probe, energy)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
