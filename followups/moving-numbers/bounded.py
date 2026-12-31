"""Bounded integer interactions. Run alongside verify.py."""
from fractions import Fraction as F
from random import Random
from verify import EXAMPLE, mixed, first_arrivals, reference_views, views, cells

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def edge_kick(distance, scale, cap):
    # Round to nearest with ties away from zero, once per undirected edge.
    z = min(abs(distance), cap*scale)
    denominator = 24*scale*scale
    numerator = z*(4*scale*scale+z*z)
    absolute = (numerator + denominator//2)//denominator
    return -absolute if distance < 0 else absolute


def integrate(kicks, edges, scale, cap, ticks=6):
    # No layer numbers, gate locations, operand roles or expected answers.
    x = [0]*len(kicks)
    velocity = [scale*a for a in kicks]
    momentum = sum(velocity)
    for n in range(1, ticks+1):
        clipped = 0
        for i, j in edges:
            z = x[j]-x[i]
            clipped += abs(z) > scale*cap
            w = edge_kick(z, scale, cap)
            velocity[i] += w
            velocity[j] -= w
        x = [u+v for u, v in zip(x, velocity)]
        assert sum(velocity) == momentum and sum(x) == n*momentum
        yield x, clipped


def degree(g):
    counts = [0]*len(g.launch)
    for i, j in g.edges:
        counts[i] += 1
        counts[j] += 1
    return max(counts)


def check(args, cap=20, scale=24, verbose=False):
    g, stages = mixed(*args)
    predicted = first_arrivals(g.launch, g.edges, g.level)
    error = None
    total = 0
    for n, (x, count) in enumerate(integrate(g.launch, g.edges, scale, cap), 1):
        total += count
        for i, tick in enumerate(g.level):
            if n <= tick and x[i] != (scale*predicted[i] if n == tick else 0):
                error = error or (n, i)
        if verbose:
            print("tick", n, "peak in grid units", max(map(abs, x)), "clipped", count)
    pair = tuple(F(x[p[0]], scale) for p in stages[-1])
    if error is None:
        assert cells(stages[-1], x) == tuple(a*scale for a in pair)
        assert views(pair) == tuple(reference_views(args))
    return pair, error, total


def run_checks():
    g, _ = mixed(*EXAMPLE)
    delta = degree(g)
    bound = 6*96 + 15*delta*(4*20+20**3)
    print("degree", delta, "tick-six bound in integer units", bound)
    assert max(bound*2, 480*(4*24**2+480**2)+12*24**2) < 2**31
    for z in range(-20, 21):
        assert edge_kick(24*z, 24, 20) == 4*z+z**3
    print("example", check(EXAMPLE, verbose=True))
    worst = ((2, 2),)*4
    rng = Random(78002)
    cases = [EXAMPLE, worst, ((0, 0),)*4, ((2, -1),)+EXAMPLE[1:]]
    cases += [tuple((rng.randint(-2, 2), rng.randint(-2, 2)) for _ in range(4))
              for _ in range(36)]
    total = 0
    for args in cases:
        pair, err, clipped = check(args)
        assert err is None
        total += clipped
    print("full tests", len(cases), "clipped edge updates", total)
    for args, scale, cap in [(EXAMPLE, 1, 20), (worst, 24, 19), (EXAMPLE, 24, 2)]:
        pair, err, _ = check(args, cap, scale)
        print("control scale cap", scale, cap, "cells", *pair, "first bad site", err)
        assert err and views(pair) != tuple(reference_views(args))


if __name__ == "__main__":
    run_checks()
