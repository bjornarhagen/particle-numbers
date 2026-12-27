"""Replay the 426 witnesses, graph obstructions and angle decoders."""

import argparse
import csv
from fractions import Fraction as Q
from math import floor, lcm
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def source(name, columns):
    with (ROOT/name).open(encoding="ascii", newline="") as handle:
        data = list(csv.reader(handle))
    assert data[0] == columns.split()
    return iter(data[1:])


def samples(q, k, a, mode, gap, reduce):
    # Build h by its values, retaining a duplicate at the end of the lap.
    size = q*k
    h, noise = [Q(0)], []
    d = q//2 if mode or (k == 1 and 2*q*gap < 1) else 1
    s = min(a, 1-Q(d, q) if k == 1 else Q(1, 2))
    if reduce:
        assert k == 1 and s == a and q % 2 == 0
        s *= Q(63, 64)
    for j in range(size):
        r, col = divmod(j, k)
        w = Q(0)
        if mode:
            w = (s/2-Q(1, 4))*(1-2*(r % 2))
            v = s*(1-2*(r % 2)) if col == k-1 else Q(0)
        elif gap*2*q == 1:
            v = Q(0)
        elif k == 1:
            v = s if j < d else s*Q(-d, q-d)
        elif col == k-1:
            v = -s if r else s
        else:
            v = (Q(q-2, 2*q) if r <= 1 else s-Q(1, q))/(k-1)
        h.append(h[-1]+v)
        noise.append(w)
    assert h[-1] == 0
    return d, h[:-1], noise


def increments(h, stride=1):
    return [v-u for u, v in zip(h, h[stride:]+h[:stride])]


def interpolate(h, bound):
    steps = increments(h)
    assert sum(steps) == 0 and all(-bound <= x <= bound for x in steps)
    for j, step in enumerate(steps):
        if abs(step) == bound:
            curve = [(0, step), (1, step)]
        else:
            left = steps[j-1]
            right = steps[(j+1) % len(steps)]
            if abs(left) < bound:
                left = Q(0)
            if abs(right) < bound:
                right = Q(0)
            width = (1-abs(step)/bound)/4
            top = (2*step-width*(left+right))/(2-2*width)
            curve = [(0, left), (width, top), (1-width, top), (1, right)]
        if not j:
            first = curve[0][1]
        else:
            assert previous == curve[0][1]
        previous = curve[-1][1]
        area = Q(0)
        for (x, v), (y, w) in zip(curve, curve[1:]):
            assert 0 <= x < y <= 1 and max(abs(v), abs(w)) <= bound
            area += (y-x)*(v+w)/2
        assert area == step
    assert previous == first


def nearest(x, reference):
    low = x+floor(reference-x)
    best = min(reference-low, low+1-reference)
    return [v for v in (low, low+1) if abs(reference-v) == best]


def pair(q, k, mode, a, delta, gap, closed):
    d, h, w = samples(q, k, a, mode, gap, False)
    S = increments(h)
    assert sum(S) == 0 and all(abs(step) <= a for step in S)
    extreme = sum(step in (a, -a) for step in S) if a else 0
    opposed = sum(abs(t) == 2*a for t in increments(S)) if a else 0
    assert bool(opposed) == closed
    D = [Q(d, q)+t for t in increments(h, k)]
    assert increments(D) == increments(S, k)
    assert max(map(abs, increments(D))) <= 2*a
    for j in range(k):
        assert sum(D[j::k]) == d
    if mode:
        assert max(map(abs, w)) == 2*gap
        assert all((u+v).denominator == 1 for u, v in zip(D, increments(w, k)))
    else:
        assert max(min(t % 1, (-t) % 1) for t in D) == 2*gap

    n = q*(floor(delta/q)+1)
    assert n > delta and n % q == 0 and (n+d) % q == d
    changed, actual, noise = samples(q, k, a, mode, gap, closed)
    assert d == changed
    interpolate(actual, a)
    high = [Q(n+d, q)+t for t in increments([v/2 for v in actual], k)]
    low = [Q(n, q)+t for t in increments([-v/2 for v in actual], k)]
    if mode:
        first = [v/2 for v in noise]
        second = [-v/2 for v in noise]
        raised = [x+z for x, z in zip(high, increments(first, k))]
        lowered = [y+z for y, z in zip(low, increments(second, k))]
        assert all((x-y).denominator == 1 for x, y in zip(raised, lowered))
        cost = max(map(abs, first+second))
    else:
        offsets = []
        for x, y in zip(high, low):
            lift = nearest(x, y)[0]
            midpoint = (lift+y)/2
            f, g = midpoint-lift, midpoint-y
            assert (x+f) % 1 == (y+g) % 1
            offsets.extend((abs(f), abs(g)))
        cost = max(offsets)
    assert cost == gap+(a/(128*(mode+1)) if closed else 0)
    return d, extreme, opposed, cost


def graphs(q, k, mode, a, gap):
    if q >= 6 or k >= 3 or gap == 0:
        return 0
    size, count = q*k, 0
    V = size*(mode+1)
    scale = (V+1)*lcm(a.denominator, gap.denominator, q)
    step = int(a*scale)
    strict = int(2*gap*scale)-1
    for bits in range(1 << size):
        code = [(bits >> j) & 1 for j in range(size)]
        d = sum(code[::k])
        if not 0 < d < q or any(sum(code[c::k]) != d for c in range(1, k)):
            continue
        edges = []
        for j, m in enumerate(code):
            after = (j+1) % size
            edges.extend(((j, after, step), (after, j, step)))
            x, y = j+size*mode, (j+k) % size+size*mode
            diff = m*scale-d*(scale//q)
            if mode:
                edges.extend(((j, x, strict), (x, j, strict)))
                edges.extend(((x, y, diff), (y, x, -diff)))
            else:
                edges.extend(((x, y, diff+strict), (y, x, strict-diff)))
        costs = [0]*V
        for _ in range(V):
            old = costs
            costs = old.copy()
            for x, y, value in edges:
                costs[y] = min(costs[y], old[x]+value)
        assert any(now < prev for now, prev in zip(costs, old))
        count += 1
    return count


def round_turn(value):
    choices = nearest(Q(0), value)
    assert len(choices) == 1
    return int(choices[0])


def follow(angles):
    path = [angles[0]]
    for entry in angles[1:]+angles[:1]:
        choices = nearest(entry, path[-1])
        assert len(choices) == 1
        path.append(choices[0])
    assert path.pop() == path[0]
    return path


def one_cycle(angles, q, a, eta):
    passing = []
    for label in range(q):
        middle = Q(label, q)
        total = Q(0)
        for x in angles:
            lifts = nearest(x, middle)
            if any(2*abs(y-middle) > a+2*eta for y in lifts):
                break
            assert len(lifts) == 1
            total += lifts[0]
        else:
            if abs(total-label) <= q*eta:
                passing.append(label)
    assert len(passing) == 1
    return passing[0]


def six():
    values = list(map(Q, (0, -30, -60, -60, -50, -30)))
    interpolate(values, Q(60))
    raw = [Q(v, 360) for v in (300, 330, 10, 30, 50, 0)]
    actual = [1+t/360 for t in increments(values, 2)]
    assert [x % 1 for x in actual] == raw
    assert [360*x for x in follow(raw)[::2]] == [300, 370, 410]
    assert round_turn(sum(follow(raw)[::2])) % 3 == 0


def decoder(q, k, mode, a, delta, eta):
    size = k*q
    f = [Q(15, 32)*a*min(j, size-j) for j in range(size)]
    interpolate(f, a/2)
    first = q*(floor(delta/q)+1)
    true = increments(f, k)
    tags = ([eta]*size, [(-eta if j % 2 else eta) for j in range(size)],
            [(-eta if j % 2 else eta) for j in range(q) for _ in range(k)])
    right = naive = wraps = tests = 0
    for errors in tags:
        measured = increments([u+v for u, v in zip(f, errors)], k) if mode else [
            x+z for x, z in zip(true, errors)]
        diffs = increments(errors, k) if mode else errors
        for j in range(size):
            assert measured[j]-true[j] == diffs[j]
            assert abs(diffs[j]) <= eta*(1+mode)
        for n in range(first, first+q):
            assert n > delta
            z = [(Q(n, q)+x) % 1 for x in measured]
            if q % 2 and k == 1:
                r = one_cycle(z, q, a, eta)
            else:
                r = round_turn(sum(follow(z)[::k])) % q
            tests += 1
            right += r == n % q
            naive += round_turn(sum(z[::k])) % q == n % q
            wraps += any(abs(x) > Q(1, 2) for x in increments(z))
    assert tests == right == q*3
    return eta, tests, right, naive, wraps


def resolution(q, k, mode, a):
    adjacent = max(Q(0), Q(1, 2)-a)
    if mode:
        return adjacent/4, k == 1 and 0 < 2*a <= 1
    value = adjacent
    if k == 1:
        per_d = [max(Q(q-d, q)-a, Q(d, q)-a) for d in range(1, q)]
        value = max(adjacent, min(per_d))
    column = Q(1, q)
    closed = k == 1 and 2*a <= 1 and q % 2 == 0 and value < column
    return min(column, value)/2, closed


def menu():
    for q in (3, 4, 5, 6, 7, 8, 9, 10, 16, 19):
        for k in (1, 2, 3, 8):
            p = q+int(q % 2 and k == 1)
            for mode in [0, 1]:
                if mode and q % 2:
                    continue
                for i, u in enumerate((0, p-2, 2*p-4, 2*p-2, 2*p, 2*p+4)):
                    yield q, k, mode, i, Q(u, 4*q)


def audit(verbose):
    bounds = source("thresholds.csv", "q k mode i a delta limit closed exact "
                    "d extreme opposed bad_eta graphs")
    tests = source("decoders.csv", "q k mode i eta tested correct naive wraps")
    six()
    limits, closed_at = {}, [0, 0]
    total = tested = 0
    misses = []
    for q, k, mode, i, a in menu():
        prefix = q, k, mode, i
        delta = q*k*a/2
        limit, closed = resolution(q, k, mode, a)
        exact = closed or limit > 0
        witness = pair(q, k, mode, a, delta, limit, closed)
        number = graphs(q, k, mode, a, limit)
        row = *prefix, a, delta, limit, int(closed), int(exact), *witness, number
        assert next(bounds, None) == list(map(str, row)), row
        if verbose:
            print("426 threshold", *row)
        limits[prefix] = limit
        closed_at[mode] += closed
        total += number
        if exact:
            tested += 1
            eta = limit if closed else limit-limit/64
            recovered = decoder(q, k, mode, a, delta, eta)
            answer = *prefix, *recovered
            assert next(tests, None) == list(map(str, answer)), answer
            if verbose:
                print("426 decoder", *answer)
            if recovered[3] == recovered[1]:
                misses.append(("naive", *prefix))
            if not recovered[4]:
                misses.append(("wrap", *prefix))
    assert len(limits) == 360 and next(bounds, None) is None and next(tests, None) is None
    compared = [value > limits[q, k, 0, i] for (q, k, m, i), value in limits.items() if m]
    assert len(compared) == 120
    for name, actual, expected in (("graphs", total, 1872), ("decoders", tested, 250),
                                   ("direct closed", closed_at[0], 10),
                                   ("shared closed", closed_at[1], 20),
                                   ("shared", sum(compared), 28)):
        if actual != expected:
            misses.append((name, actual))
    print("426 checked", len(limits), "thresholds,", tested, "decoders and", total, "graphs")
    print("Forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    audit(parser.parse_args().details)
