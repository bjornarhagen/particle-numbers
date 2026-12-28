"""Harmonic pointers, exchange Hamiltonians and counterfactual loss tests."""

import csv
from decimal import Decimal, localcontext
from math import acos, cos, floor, pi, sin, sqrt
from pathlib import Path
from random import Random

ROOT = Path(__file__).resolve().parent
LAW = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
UNIT = 10**12
OMEGA = sqrt(2)
ZERO = (0., 0.)


def source(name, path):
    location = ROOT/name
    if not location.exists():
        location = ROOT.parent/path/"tests.csv"
    with location.open(newline="") as stream:
        reader = csv.reader(stream)
        next(reader)
        for row in reader:
            j, y, d, *values = map(int, row)
            if j == 1:
                yield (y, d), values


def inputs():
    boxes = dict(source("enclosure_table.csv", "659-enclosure"))
    device = {}
    for key, (d0, w0, *_) in source("pointer_table.csv", "654-pointer"):
        low, high, left, right = boxes[key]
        assert low*100000 <= d0 <= high*100000
        assert left*100000 <= w0 <= right*100000
        y, d = key
        assert abs(d0/UNIT-d) < .000651 and abs(w0/UNIT-d) < .001028
        device[y, d] = d0/UNIT, w0/UNIT
    assert len(device) == len(boxes) == 56
    samples = {}
    for y in range(431, 1132, 100):
        for mode in range(14):
            array = []
            for d in range(-3, 4):
                D, W = device[y, d]
                if mode == 0:
                    D = W = d
                if mode == 2:
                    argument = OMEGA/64
                    D = W = d*sin(argument)/argument
                if mode == 10:
                    W += .01
                x = W/3.01 if mode == 13 else cos(pi*W)
                array.append((D, x))
            samples[y, mode] = array
    return samples


def stream(seed, j, rate, law):
    rng = Random(seed)
    for step in range(4096):
        event = rng.randrange(2048)
        switch = rng.randrange(1000)
        if step:
            rate ^= event < j
            law ^= switch < (2, 200)[rate]
        level = 431+100*rng.randrange(8)
        truth = rng.randrange(3)-1
        index = rng.randrange(40)
        for q, weight in enumerate(LAW[law], -2):
            index -= weight
            if index < 0:
                break
        yield law, level, truth, truth-q


def ticket(law, d):
    return {s: LAW[law][s-d+2] for s in (-1, 0, 1) if abs(s-d) <= 2}


CASES = [[ticket(law, d) for d in range(-3, 4)] for law in (0, 1)]


def retain(v):
    t = max(0., min(1., (v-.03)/.02))
    return .8+.1875*t*t*(3-2*t)


def flow(state, quarter):
    q, p = state
    return (p/OMEGA, -OMEGA*q) if quarter else (-q, -p)


def energy(state):
    q, p = state
    return q*q + p*p/2


def rotation(state, retained):
    # Rotate coordinate and momentum pairs with a blank partner at rest.
    angle = acos(retained)
    a, b = cos(angle), sin(angle)
    q, p = state
    assert q == 0
    return (a*q, a*p), (b*q, b*p)


def kick(state, slope):
    q, p = state
    result = q, p-slope
    return result, energy(result)-energy(state)


def motion(m, u, v, x, losses):
    # Integrate exactly from release. The read and inverse compose to identity.
    M, U, V = [flow(pair, True) for pair in ((m, 0.), (u, 0.), (0., OMEGA*v))]
    slow = retain(V[0])
    M, dump_m = rotation(M, slow)
    U, dump_u = rotation(U, .95)
    M, work_m = kick(M, OMEGA*.0125*x)
    U, work_u = kick(U, OMEGA*.05*x)
    M, U, V = [flow(pair, True) for pair in (M, U, V)]
    V, dump_v = rotation(V, .998)
    V, work_v = kick(V, OMEGA*.002*U[0]**2)
    M, U, V = [flow(pair, False) for pair in (M, U, V)]
    assert M[1] == U[1] == V[0] == 0.
    for i, tail in enumerate((dump_m, dump_u, dump_v)):
        losses[i] += energy(tail)
    losses[3] += work_m+work_u+work_v
    return M[0], U[0], V[1]/OMEGA


def probe(m, x, v):
    M, _ = rotation(flow((m, 0.), True), retain(v))
    M, _ = kick(M, OMEGA*.0125*x)
    return flow(flow(M, True), False)[0]


# The planned threshold challenge. Replay the complete affected prefix with
# decimal arithmetic, recomputing cosines from the original integer table.
def high_precision(records, mode, step, symbol, kind, digits):
    D = Decimal
    with localcontext() as context:
        context.prec = digits
        pi_d = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342")
        signals = {}
        for key, (d0, w0, *_) in source("pointer_table.csv", "654-pointer"):
            y, d = key
            score, w = D(d0)/UNIT, D(w0)/UNIT
            if mode == 0:
                score = w = D(d)
            if mode == 2:
                # sinc(sqrt(2)/64)
                value = term = D(1)
                for i in range(1, 28):
                    term *= -D(2)/(64**2*(2*i)*(2*i+1))
                    value += term
                score = w = value*d
            if mode == 10:
                w += D(".01")
            z = pi_d*(w-d)
            value = term = D(1)
            for i in range(1, 28):
                term *= -z*z/((2*i)*(2*i-1))
                value += term
            write = w/D("3.01") if mode == 13 else value*(1-2*(d % 2))
            signals[key] = score, write

        m, u, v = D(0), D(0), D(".04")
        for n, (_, y, _, d) in enumerate(records):
            z = min(D(1), max(D(0), 50*v-D("1.5")))
            if mode == 6:
                z = 1-z
            a = D(".8")+D(".1875")*z*z*(3-2*z)
            if n == step and kind != "rounding":
                shift = m
                if kind in ("low", "high"):
                    shift = low if kind == "low" else high
                elif mode == 8:
                    shift /= 80*(1-a)
                elif mode == 9:
                    shift = D(0)
                return signals[y, symbol][0]+D(".4375")+shift/2

            x = signals[y, d][1]
            low, high = D(".8")*m+x/80, D(".9875")*m+x/80
            if mode in (3, 8):
                a = D(".9875")
            if mode == 4:
                a = D(".8")
            if mode == 5:
                a = D(".89375")
            m = a*m+x*(1-a if mode == 7 else D(".0125"))
            u = (19*u+x)/20
            v = (499*v+u*u)/500
            if mode in (11, 12):
                if n == step:
                    return v
                scale = 256 if mode == 11 else 4096
                v = D(int(v*scale+D(".5")))/scale
    raise AssertionError("No flagged observation")


def resolve(seed, j, rate, law0, events):
    if not events:
        return
    records = list(stream(seed, j, rate, law0))
    for n, k, symbol, kind, before in events:
        lower, upper = [high_precision(records, k, n, symbol, kind, p) for p in (52, 80)]
        assert abs(lower-upper) < Decimal("1e-46")
        with localcontext() as ctx:
            ctx.prec = 80
            if kind == "rounding":
                scale = 256 if k == 11 else 4096
                boundary = (Decimal(floor(before*scale))+Decimal(".5"))/scale
            else:
                boundary = min((Decimal(sign)*Decimal(".5")+Decimal(noise)
                                for sign in (-1, 1)
                                for noise in ("0", "-.000002", ".000002", "-.01", ".01")),
                               key=lambda b: abs(Decimal(before)-b))
            old = Decimal(before)-boundary
            new = upper-boundary
            print("668 precision", j, seed, rate, law0, n, k, symbol, kind,
                  "offsets", float(old), float(new), "boundary", boundary, flush=True)
            assert abs(new) > Decimal("1e-40") and new*old > 0


def count(mode, totals, law, sampled, truth, table, bias, reference, events, step):
    # Integrate every possible fresh case before writing the sampled one.
    labels = []
    for i, (D, _) in enumerate(table):
        score = D+bias
        answer = (score > .5)-(score < -.5)
        margin = abs(abs(score)-.5)
        totals[5] = min(totals[5], margin)
        totals[6] = min(totals[6], margin, abs(margin-.000002), abs(margin-.01))
        if margin <= 1e-12 or abs(margin-.000002) <= 1e-12 or abs(margin-.01) <= 1e-12:
            events.append((step, mode, i-3, "score", score))
        labels.append(answer)
        ticket_counts = CASES[law][i]
        hits = ticket_counts.get(answer, 0)
        totals[1] += hits
        if margin > .000002:
            totals[2] += hits
        if margin > .01:
            totals[3] += hits
        if mode and answer != reference[i]:
            totals[4] += sum(ticket_counts.values())
        if mode == 1:
            # After-plan shuffle. Use every pointer with both present laws.
            totals[7] += hits + CASES[1-law][i].get(answer, 0)
    totals[0] += labels[sampled+3] == truth
    return labels


def interventions(probes, law, table, track, events, step):
    left, right = probes
    for i, (D, _) in enumerate(table):
        scores = D+7/16+left/2, D+7/16+right/2
        one, two = [(s > .5)-(s < -.5) for s in scores]
        track[4] = min(track[4], *(abs(abs(s)-.5) for s in scores))
        for tag, score in zip(("low", "high"), scores):
            if abs(abs(score)-.5) <= 1e-12:
                events.append((step, 1, i-3, tag, score))
        counts = CASES[law][i]
        track[0] += counts.get(one, 0)
        track[1] += counts.get(two, 0)
        if one != two:
            track[2] += sum(counts.values())
        track[3] = max(track[3], abs(scores[1]-scores[0]))


def controls(mode, m, u, v, x, row, events, step):
    a = retain(v)
    if mode in (3, 8):
        a = .9875
    if mode == 4:
        a = .8
    if mode == 5:
        a = retain(.04)
    if mode == 6:
        a = retain(.08-v)
    gain = 1-a if mode == 7 else .0125
    m = a*m+gain*x
    u = .95*u+.05*x
    v = .998*v+.002*u*u
    if mode in (11, 12):
        grid = 256 if mode == 11 else 4096
        frac = v*grid % 1
        row[6] = min(row[6], abs(frac-.5)/grid)
        if abs(frac-.5)/grid <= 1e-12:
            events.append((step, mode, None, "rounding", v))
        v = floor(grid*v+.5)/grid
    return m, u, v


def simulate(seed, j, samples):
    totals = [[0, 0, 0, 0, 0, 1., 1., 0] for _ in range(14)]
    losses = [0.]*5
    track = [0, 0, 0, 0., 1.]
    for rate in range(2):
        for law0 in range(2):
            state = [(0., 0., .04)]*14
            probes = None
            events = []
            for step, (law, y, truth, d) in enumerate(stream(seed, j, rate, law0)):
                if probes is not None:
                    interventions(probes, law, samples[y, 1], track, events, step)
                reference = None
                for k, row in enumerate(totals):
                    m, u, v = state[k]
                    if k == 9:
                        m = 0.
                    bias = 7/16 + m/2*(.0125/(1-retain(v)) if k == 8 else 1.)
                    data = samples[y, k]
                    result = count(k, row, law, d, truth, data, bias, reference, events, step)
                    if not k:
                        reference = result
                    x = data[d+3][1]
                    if k == 1:
                        state[k] = motion(m, u, v, x, losses)
                        probes = probe(m, x, .03), probe(m, x, .05)
                        assert abs((probes[1]-probes[0])-.1875*m) < 1e-9
                    else:
                        state[k] = controls(k, m, u, v, x, row, events, step)
            resolve(seed, j, rate, law0, events)
            losses[4] += sum(z*z for z in state[1])
    residue = abs(4*.04**2 + losses[3]-sum(losses[:3])-losses[4])
    nearest = min(track[4], *(row[6] for row in totals))
    print(j, seed, "balance", residue, "closest", nearest,
          "shuffled / 3932160", totals[1][7], flush=True)
    assert residue < 1e-8  # resolve() above handles every near-boundary case.
    tests = [(j, seed, k, 16384, *row[:5], round(row[5]*UNIT))
             for k, row in enumerate(totals)]
    audit = (j, seed, *track[:3], round(track[3]*UNIT), *(round(z*UNIT) for z in losses))
    return tests, audit


def main():
    samples = inputs()
    # Prepared-state intervention with the drive blocked.
    assert abs(probe(.13, 0., .03)-.104) < 1e-12
    assert abs(probe(.13, 0., .05)-.128375) < 1e-12
    with (ROOT/"tests.csv").open("w", newline="") as one, (ROOT/"controls.csv").open("w", newline="") as two:
        tests = csv.writer(one, lineterminator="\n")
        checks = csv.writer(two, lineterminator="\n")
        tests.writerow("j seed mode cases hits expected tight safe differ margin".split())
        checks.writerow("j seed low high differ peak mLoss uLoss vLoss work final".split())
        for j in (1, 16):
            for seed in range(667201, 667205):
                rows, audit = simulate(seed, j, samples)
                tests.writerows(rows)
                checks.writerow(audit)


if __name__ == "__main__":
    main()
