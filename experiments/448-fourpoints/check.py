"""Replay both thresholds, block choices and every modular candidate test."""

import argparse
import csv
from fractions import Fraction as Q
from math import isqrt, lcm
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


def closest(points, size):
    """Points sorted by location then shift. Include the closing gap."""
    best, shift = size+points[0][0]-points[-1][0], abs(points[-1][1]-points[0][1])
    x, a = points[0]
    for y, b in points[1:]:
        gap = y-x
        if gap < best or (gap == best and abs(b-a) < shift):
            best, shift = gap, abs(b-a)
        x, a = y, b
    return best, shift


def signed(u):
    return (u+Q(1, 2)) % 1-Q(1, 2)


def witness(size, d, smallest, k, label):
    limit = size//4
    assert 0 < k < limit-int(label) and 0 <= smallest <= 4
    s, end = Q(1, size), Q(d+1, size)
    gap = signed((end-s)*k)
    assert abs(gap)*size == smallest
    if label:
        start = 3 if k % 2 and k+2 < limit else 2
        other = start+k
        assert other == limit or (other >= 4 and other % 2 == 0)
    else:
        start = 1
    assert start+k <= limit
    target = (start*(end-s)+gap/2) % 1
    for n, expected in ((start, gap/4), (start+k, -gap/4)):
        phi = (expected-n*s) % 1
        first = (phi+n*s) % 1
        second = (phi+n*end) % 1
        assert signed(0-first) == -expected
        assert signed(target-second) == expected
        assert abs(expected) <= Q(1, size)


def two(m):
    limit = m**2
    size = 4*limit
    gaps = [{}, {}]
    for d in range(1, 2*limit+1):
        points = sorted((d*x % size, x) for x in range(limit))
        for label in (0, 1):
            if label:
                points.remove((d*(limit-1) % size, limit-1))
            gap, k = closest(points, size)
            witness(size, d, gap, k, label)
            gaps[label][d] = gap
    top = [max(g.values()) for g in gaps]
    winners = [{i for i in g if g[i] == z} for g, z in zip(gaps, top)]
    assert 4 in winners[0] <= winners[1] and all(g[4] == 4 for g in gaps)
    bonus = sorted(winners[1]-winners[0])
    allowed = []
    for p in (limit, limit-1):
        x, hi = Q(314, 200*p), Q(11, 7*p)
        lo = x*(6-x*x)/6
        assert 0 < lo < hi < 1
        if 64*m*hi < 3:
            allowed.append(0)
        else:
            assert 64*m*lo > 3
            allowed.append(1)
    return (m, size, *top, *map(len, winners), len(bonus), *(bonus+[0, 0])[:2],
            *allowed), bonus


def profile(m, b):
    size = 4*m**2
    tiny = Q(1, size**5)
    slope = (Q(0), Q(1, 4), Q(1, 4), Q(1, 4), Q(size-1, 2*size))[b]
    bound = Q(63, 128) if b == 3 else Q(1, 8)
    alpha = 1-2*bound
    noise = Q(1-2*slope, 16*m)*alpha
    arch = [
        [], [(Q(size, 13), Q(size, 2), 1)], [(-1, Q(5), 1)], [(0, Q(9, 8), 1)],
        [(0, Q(3), 2), (size//2, Q(size, 4), 1)]
    ][b]
    powers = [Q(1)]
    for i in range(1, 5):
        powers.append(powers[-1]*2*i/(2*i+1))
    heights = [int(not arch)]*size
    mass = tiny*tiny if arch else (1+tiny)**2
    energy = Q(0)
    for center, radius, height in arch:
        R = radius/size
        area, norm = 2*R*powers[2], 2*R*powers[4]
        derivative = 32*(powers[2]-powers[3])/R
        assert area*15 == 16*R and norm*315 == 256*R and derivative*105*R == 256
        mass += height*(2*tiny*area+height*norm)
        energy += height**2*derivative
        for j in range(size):
            x = (j-center+size//2) % size-size//2
            if abs(x) < radius:
                assert not heights[j]
                heights[j] = height*((radius+x)*(radius-x)/radius**2)**2
    assert len(arch) != 2 or arch[0][1]+arch[1][1] <= size//2
    assert mass >= Q(1, 9*m*m)
    assert energy/mass <= (Q(314, 100)*size*bound)**2
    assert (tiny/noise+Q(11, 28*m))**2 < mass and max(heights) <= 2
    scale = lcm(*(x.denominator for x in heights)) if arch else 1
    lengths = [x.numerator*(scale//x.denominator) for x in heights]
    return lengths, mass*scale**2, alpha, slope, noise


def representatives(values, size, width):
    for left in range(0, size, width):
        block = values[left:left+width]
        yield left+block.index(max(block))


def selection(w, mass, alpha, slope, noise):
    size = len(w)
    p, length = [], []
    for j in range(size):
        candidates = sorted((i % size for i in range(j-2, j+3) if i != j))
        partner = max(candidates, key=w.__getitem__)
        p.append(partner)
        length.append(min(w[partner], w[j]))
    best = max(range(size), key=length.__getitem__)
    limit = mass*(size*noise/(1-2*slope))**2
    assert Q(2*sum(x**2 for x in length), size) >= mass*(alpha-noise)**2
    if length[best]**2 > limit:
        return (best, -1, best, p[best], -1, 0, 0), [(best, p[best], length[best])]

    # Convert each positive length to exact integer distance limits.
    def distances(x):
        if not x:
            return size+1, 0
        a = x*x*limit.denominator
        b = limit.numerator
        return isqrt(b//a)+1, isqrt((size**2*a)//(4*b))

    bounds = [distances(x) for x in length]
    partners = 0
    for j, (lo, _) in enumerate(bounds):
        steps = (j-best) % size
        partners += lo <= min(steps, size-steps) <= bounds[best][1]
    seen = 0
    for power in range((size//64).bit_length()):
        width = 1 << power
        choices = list(representatives(length, size, width))
        assert len(choices)*width >= size > (len(choices)-1)*width
        if width == 1 and bounds[best][0] > 33:
            # Every first-level pair fails the strict distance requirement.
            assert all(lo > 33 for lo, hi in bounds)
            seen += size*33
            continue
        both = choices+choices
        for position, u in enumerate(choices):
            for v in both[position+1:position+34]:
                seen += 1
                step = abs(u-v)
                q = min(step, size-step)
                i, j = sorted((u, v), key=lambda z: (-length[z], z))
                if bounds[j][0] <= q <= bounds[i][1]:
                    assert (q*length[j])**2 > limit
                    assert (size*length[i])**2 >= 4*q*q*limit
                    assert 0 < seen < 67*size and q >= 2
                    return (best, partners, i, p[i], j, q, seen), [
                        (i, p[i], length[i]), (i, j, length[j])]
    raise AssertionError("No pair met both integer limits")


def filter_counts(possible, observed, step, slope, noise_square):
    # On the common lattice the pad rounds down exactly, even at a tie.
    unit = lcm(observed.denominator, step.denominator, (step*slope).denominator)
    y = int(unit*observed)
    delta = int(unit*step)
    pad = int(unit*step*slope)
    sq = unit**2*noise_square
    root = isqrt(sq.numerator//sq.denominator)
    assert root*root <= sq < (root+1)**2
    bound = pad+root
    assert 4*bound < unit
    hits = []
    lift = None
    for n in possible:
        turns, rest = divmod(y-n*delta, unit)
        if rest <= bound or rest >= unit-bound:
            hits.append(n)
            wrapped = turns+(rest >= unit-bound)
            assert lift is None or lift == wrapped
            lift = wrapped
    assert hits and hits[-1]-hits[0]+1 == len(hits)
    return hits, observed-lift


def decode(m, counts, w, mass, slope, noise, pairs):
    size = len(w)
    calls = {i for item in pairs for i in item[:2]}
    assert 1 < len(calls) <= 3
    phase = {}
    for j in calls:
        assert w[j] > 0 and (w[j]*noise/(32*m))**2 <= mass*(noise/4)**2
        half, x = divmod(2*j, size)
        bend = slope*Q(x*(size-x), 2*size*size)
        if half:
            bend = -bend
        phase[j] = Q(1, 7)+bend+(-1 if j % 2 else 1)*noise/(32*m)
    choices = []
    for u, v, weight in pairs:
        a, b = sorted((u, v))
        if 2*(b-a) > size:
            a, b = b, a
        t = Q((b-a) % size, size)
        assert weight <= min(w[u], w[v]) and weight**2 > mass*noise**2
        pad2 = mass*noise**2/(4*weight**2)
        assert 0 < t <= Q(1, 2) and 4*slope*t < 1
        assert 16*pad2 < (1-4*slope*t)**2
        choices.append((a, b, t, pad2))
    assert size*choices[0][2] in (1, 2)
    assert 4*choices[-1][3] < ((1-2*slope)*choices[-1][2])**2

    sizes = []
    for n in counts:
        y = {k: (phase[k]+Q(k*n, size)) % 1 for k in calls}
        survivors = range(1, m*m+1)
        for index, (i, j, step, pad2) in enumerate(choices):
            span = (survivors[-1]-survivors[0])*step
            assert 2*span <= 1
            slack = 1-span-2*slope*step
            assert slack > 0 and slack*slack > 4*pad2
            survivors, exact = filter_counts(survivors, y[j]-y[i], step, slope, pad2)
            assert n in survivors and exact == n*step+phase[j]-phase[i]
            assert max(0, abs(exact-n*step)-slope*step)**2 <= pad2
            if index == 0:
                sizes.append(len(survivors))
                if len(choices) == 2:
                    assert ((len(survivors)-1)*pairs[0][2]*(1-2*slope))**2 <= mass*(size*noise)**2
        assert survivors == [n]
    peak = max(sizes)
    return len(calls), sum(sizes), peak, counts[sizes.index(peak)]


def audit(details):
    costs = table("costs.csv", "M J count_gap label_gap count_best label_best extra d1 d2 grid any", 7)
    arcs = table("arcs.csv", "M J b positive best partners i p j q visits calls first worst n", 36)
    failed = []
    def check(key, ok):
        if not ok:
            failed.append(key)

    tests = 0
    for m, width in [(10, 1), (11, 3), (20, 3), (32, 6), (33, 7), (34, 7), (40, 7),
                     (177, 33)]:
        maximum, size = m**2, 4*m**2
        if m != 177:
            row, bonus = two(m)
            assert next(costs) == row
            if details:
                print("448 costs", *row)
            check(("gaps", m), row[2] == row[3] == 4)
            extra = [maximum+1, size//2-2] if maximum % 4 == 0 else []
            check(("extra", m), bonus == extra)
            check(("grid", m), row[-2] == int(m < 34))
            check(("any", m), row[-1] == int(m < 34))
            if m == 10:
                check(("count", m), row[4] == 20)
                check(("label", m), row[5] == 22)
            counts = range(1, maximum+1)
        else:
            counts = [1, 2, 3, maximum//2, maximum]
        for b in ([0] if m == 177 else range(5)):
            w, mass, alpha, slope, noise = profile(m, b)
            data, pairs = selection(w, mass, alpha, slope, noise)
            stats = decode(m, counts, w, mass, slope, noise, pairs)
            row = (m, size, b, sum(v > 0 for v in w), *data, *stats)
            assert next(arcs) == row
            if details:
                print("448 arcs", *row)
            tests += len(counts)
            best, other, i, p, j, q, seen = data
            calls, _, peak, _ = stats
            if b == 0:
                check(("worst", m), peak == width)
                if m == 177:
                    check(("q", m), q == 34)
                    check(("visits", m), seen > size*33)
            if b == 4:
                check(("best", m), best == 0)
                if m <= 11:
                    check(("partners", m), other == -1)
                elif m == 40:
                    check(("partners", m), other == 0)
                    check(("broad", m), min(i, p, j) > maximum and max(i, p, j) < 3*maximum)
                else:
                    check(("partners", m), other > 0)
            if b < 4 or m == 40:
                check(("calls", m, b), calls == (3, 3, 2, 2, 3)[b])
    assert tests == 27455 and next(arcs, None) is None and next(costs, None) is None
    print("448 verified 7 thresholds, 36 rows and", tests, "input trials")
    print("Forecast misses", failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
