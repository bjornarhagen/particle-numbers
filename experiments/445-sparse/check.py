"""Replay the length choices, modular candidate lists and directed changes."""

import argparse
import csv
from fractions import Fraction as Q
from math import lcm
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def table(name, labels, count):
    with (ROOT/name).open(encoding="ascii", newline="") as f:
        data = list(csv.reader(f))
    assert data[0] == labels.split() and len(data) == count+1
    for line in data[1:]:
        entry = tuple(map(int, line))
        assert list(map(str, entry)) == line and len(entry) == len(data[0])
        yield entry


def profile(m, b):
    size = 4*m**2
    tiny = Q(1, size**5)
    alpha = (Q(1, 2), Q(1, size), Q(1, 2), Q(1, 2), 0, 0, 0)[b]
    noise = [Q(1, den) for den in (720, 512*size, 1024*m, 65536*m, 2048, 128)]
    tolerance = (noise+[Q(0)])[b]
    pi_min, pi_max = Q(314, 100), Q(22, 7)

    def bounds(p):
        return (2*p, 2*p, Q(size, 2), Q(size*31, 20), 4*p/3, Q(0), Q(2*size))[b]

    L = Q(size+4, size*2)
    A = max(Q(0), 1-Q(2, size)*bounds(pi_min)/pi_min)
    B = max(Q(0), 1-L*bounds(pi_max)/pi_max)
    if b < 4:
        assert B == 0 and 0 < (128*tolerance)**2 <= (alpha*A)**2/(1+bounds(pi_max))
    elif b < 6:
        assert B == 1-L*bounds(pi_min)/pi_min
        assert 128*tolerance <= B*B+B/size
    else:
        assert B == tolerance == 0
    if tolerance:
        assert 3*m*tiny < (1-Q(6, 32)*pi_max)*tolerance

    if b in (0, 5):
        heights = [Q(1)]*size
        mass = (1+tiny)**2
    else:
        # Work in site spacings. Compute the scale by the half-arch recurrence.
        if b == 2:
            center, radius = Q(-1), Q(4)
        elif b in (3, 6):
            center, radius = Q(0), Q(9, 8)
        else:
            center, radius = Q(size, 13), Q(size, 2)
        powers = [Q(1)]
        for i in range(1, 5):
            powers.append(powers[-1]*2*i/(2*i+1))
        R = radius/size
        mean, square = 2*R*powers[2], 2*R*powers[4]
        derivative = 32*(powers[2]-powers[3])/R
        assert mean*15 == 16*R and square*315 == 256*R and derivative*105*R == 256
        mass = tiny*tiny+2*tiny*mean+square
        assert derivative/mass <= 3/R**2 <= bounds(pi_min)**2
        heights = []
        for i in range(size):
            x = (i-center+size//2) % size-size//2
            y = ((radius+x)*(radius-x)/radius**2)**2 if abs(x) <= radius else Q(0)
            heights.append(y+tiny if b == 6 else y)
    assert mass >= Q(1, 9*m**2)
    common = lcm(*[h.denominator for h in heights])
    amplitude = [h.numerator*(common//h.denominator) for h in heights]
    return amplitude, mass*common**2, Q(1-alpha, 2), tolerance, B


def grouped(w):
    size = len(w)
    levels, pairs = [], []
    for level in range((size//64).bit_length()):
        length = 2**level
        blocks = []
        for left in range(0, size, length):
            group = w[left:left+length]
            blocks.append(left+group.index(max(group)))
        levels.append(blocks)
        cycle = blocks+blocks
        for start, v in enumerate(blocks):
            for u in cycle[start+1:start+34]:
                i, j = sorted((v, u))
                if j-i > size//2:
                    i, j = j, i
                distance = (j-i) % size
                pairs.append((-min(w[i], w[j])*distance, distance, i, j))
    assert len(pairs) == sum(map(len, levels))*33 < 67*size
    for k in range(1, size//4+1):
        level = max(0, (k//16).bit_length()-1)
        block = levels[level]
        for i in range(size):
            j = (i+k) % size
            first, last = i >> level, j >> level
            assert 1 <= (last-first) % len(block) <= 33
            x, y = block[first], block[last]
            assert w[x] >= w[i] and w[y] >= w[j]
            dist = min(abs(x-y), size-abs(x-y))
            assert 7*k <= 8*dist <= 9*k
    return pairs


def all_distances(w):
    size = len(w)
    choices = []
    for k in range(1, size//2+1):
        followers = w[k:]+w[:k]
        values = [min(a, b) for a, b in zip(w, followers)]
        score = max(values)
        i = values.index(score)
        j = (i+k) % size
        assert k*2 < size or i < j
        choices.append((-score*k, k, i, j))
    return choices


def verify_list(m, b, w, mass, delta, noise, data):
    pairs = grouped(w)
    scores = all_distances(w)
    size = len(w)
    checked = []
    for step in range((m*m-1).bit_length()):
        width = (m*m-1) >> step
        cap = size//(width*2)
        v, q, i, j = min(k for k in pairs if k[1] <= cap)
        u, d, x, y = min(scores[:cap])
        row = next(data)
        assert row[:11] == (m, size, b, width, cap, i, j, q, x, y, d)
        assert row[12] == len(pairs)
        assert 0 < -v <= -u and row[11]*(-u) <= (-v)*10**12 < (row[11]+1)*(-u)
        h = width-width//2
        assert ((1-2*delta)*v*h/size)**2 > mass*noise**2
        checked.append((i, j, q, width, Q(v, u)))
    return checked


def offsets(sites, m, delta, noise, w):
    size = len(w)
    angles = {}
    for site in sites:
        b, a = divmod(2*site, size)
        correction = delta*Q(a*(size-a), 2*size*size)
        if b:
            correction = -correction
        perturbation = noise/(32*m)
        if site % 2:
            perturbation *= -1
        angles[site] = Q(1, 7)+correction+perturbation if w[site] else Q(0)
    return angles


def pair_audit(m, w, mass, delta, noise, choices):
    size, nmax = len(w), m*m
    sites = set()
    for i, j, _, _, _ in choices:
        sites.update([i, j])
    assert all(w[i] > 0 for i in sites) and len(sites) <= 2*(nmax-1).bit_length()
    phase = offsets(sites, m, delta, noise, w)
    initial = count = 0
    ends = []
    for n in range(1, nmax+1):
        observations = {j: (phase[j]+Q(n*j, size)) % 1 for j in sites}
        trials = list(range(1, nmax+1))
        finish = None
        for number, (i, j, q, width, _) in enumerate(choices, 1):
            assert trials[-1]-trials[0] <= width
            t = Q(q, size)
            observed = observations[j]-observations[i]
            pad2 = mass*noise**2/(2*min(w[j], w[i]))**2
            assert (1-(width+2*delta)*t)**2 > 4*pad2
            assert 1 > (width+2*delta)*t

            # Test the modular discrepancy directly on an integer scale.
            unit = lcm(observed.denominator, t.denominator, (delta*t).denominator)
            y = int(unit*observed)
            step = int(t*unit)
            pad = int(delta*t*unit)
            allowed = pad2*unit*unit
            survivors = []
            for candidate in trials:
                remainder = (y-step*candidate) % unit
                discrepancy = min(remainder, unit-remainder)
                if discrepancy <= pad or (discrepancy-pad)**2 <= allowed:
                    survivors.append(candidate)
            assert n in survivors and survivors == list(range(survivors[0], survivors[-1]+1))
            assert len(survivors)-1 <= width//2
            # The true lifted difference is in the original expanded interval.
            exact = n*t+phase[j]-phase[i]
            assert (exact-observed).denominator == 1
            assert max(Q(0), abs(exact-n*t)-delta*t)**2 <= pad2
            if number == 1:
                initial += len(survivors)
            count += len(survivors)
            if finish is None and len(survivors) == 1:
                finish = number
            trials = survivors
        assert trials == [n] and finish is not None
        ends.append(finish)
    return (len(sites), -1, 0, initial, count, max(ends), ends.index(max(ends))+1)


def arc_audit(m, w, mass, delta, noise, B):
    size, nmax = len(w), m*m
    missing = [i for i, length in enumerate(w) if (4*length)**2 < B*B*mass]
    if missing:
        gaps = [(j-i-2, -((i+1) % size))
                for i, j in zip(missing, missing[1:]+[missing[0]+size])]
        steps, neg = max(gaps)
        start = -neg
    else:
        steps, start = size, 0
    assert 3*(2*steps-size) >= B*size+3
    for index in range(steps+1):
        w2 = w[(start+index) % size]**2
        assert w2 and 16*w2 >= B**2*mass
        assert (noise/(32*m))**2*w2 <= (noise/4)**2*mass
    depth = (nmax-1).bit_length()
    powers = [2**i for i in range(depth)]+[nmax]
    nodes = [0]+[s for s in (nmax, 2*nmax, 3*nmax) if s < steps]+[steps]
    chosen = {(start+s) % size for s in powers+nodes}
    assert len(chosen) <= depth+5 and all(w[i] > 0 for i in chosen)
    angles = offsets(chosen, m, delta, noise, w)
    bound = 2*noise/B if B else Q(0)
    assert 0 <= bound < Q(1, 60)

    for n in range(1, nmax+1):
        values = {site: (Q(site*n, size)+angles[site]) % 1 for site in chosen}

        def change(a, b, guess):
            i, j = (start+a) % size, (start+b) % size
            seen = (values[j]-values[i]) % 1
            numerator, denominator = (guess-seen).as_integer_ratio()
            wraps = [k for k in range(-2, nmax//4+4)
                     if 2*abs(k*denominator-numerator) < denominator]
            assert len(wraps) == 1
            actual = seen+wraps[0]
            assert actual == Q((b-a)*n, size)+angles[j]-angles[i]
            assert abs(actual-Q((b-a)*n, size)) <= delta*Q(b-a, size)+bound
            return actual

        estimate = Q(0)
        for h in powers:
            estimate = change(0, h, estimate*h/size)*size/h
        assert abs(estimate-n) < Q(4, 7)
        total = sum(change(a, b, estimate*(b-a)/size) for a, b in zip(nodes, nodes[1:]))
        assert abs(total-Q(n*steps, size)) <= Q(size-steps, 2*size)+bound
        recovered = [k for k in range(1, nmax+1)
                     if 2*abs(total.numerator*size-total.denominator*k*steps)
                     < total.denominator*steps]
        assert recovered == [n]
    return len(chosen), start, steps, 0, 0, 0, 0


def audit(details):
    data = table("pairs.csv", "M J b W Q i j q all_i all_j all_q ratio12 visits", 124)
    bands = table("bands.csv", "M J b erased directions start steps first total worst n", 28)
    misses = []
    trials = 0

    def check(label, ok):
        if not ok:
            misses.append(label)

    for index, m in enumerate([10, 11, 16, 20]):
        size, N = 4*m*m, m*m
        for b in range(7):
            w, scale, delta, noise, threshold = profile(m, b)
            if b <= 3:
                chosen = verify_list(m, b, w, scale, delta, noise, data)
                summary = pair_audit(m, w, scale, delta, noise, chosen)
            else:
                summary = arc_audit(m, w, scale, delta, noise, threshold)
            row = next(bands)
            assert row == (m, size, b, len(w)-sum(x > 0 for x in w), *summary)
            if details:
                print("445 bands", *row)
            trials += N
            calls, _, length, first, _, worst, witness = summary
            if b == 0:
                check(("last", m), chosen[-1][2] == [132, 132, 512, 528][index])
                if m == 20:
                    check(("first", m), first+1 == 2*N)
                    check(("count", m), witness == 1)
                check(("depth", m), worst == 1+(m == 20))
            elif b == 1:
                check(("loss", m), any(pair[4] != 1 for pair in chosen))
                for _, _, _, width, ratio in chosen:
                    check(("ratio", m, width), ratio > Q(3, 4))
            elif b <= 3:
                for k, (_, _, distance, _, ratio) in enumerate(chosen):
                    predicted = 2 if b == 3 or k == 0 else 4
                    check(("distance", m, b, k), distance == predicted)
                    check(("best", m, b, k), ratio == 1)
                check(("sites", m, b), calls == [4, 2][b-2])
                check(("depth", m, b), worst == 1)
            elif b == 4:
                check(("run", m), Q(87, 100) < Q(length, size) < Q(89, 100))
            else:
                check(("run", m, b), length == size)
                check(("sites", m, b), calls-4 == (N-1).bit_length())
    assert next(data, None) is None and next(bands, None) is None and trials == 6139
    print("445 verified 124 pairs, 28 bands and", trials, "inputs")
    print("Forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
