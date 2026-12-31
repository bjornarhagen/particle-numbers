"""Checks for the experimental moving-port circuit. Run alongside verify.py."""
from fractions import Fraction as F
from itertools import product
from random import Random
from verify import (mixed, views, cells, first_arrivals, evolve, reference_views,
                    EXAMPLE, Circuit, Q, BETA, SLOTS)


def conv(a, b):
    return (a[0]*b[0]+a[1]*b[1], a[0]*b[1]+a[1]*b[0])


def direct(args, refs):
    a, b, c, d = args
    x = tuple(v*refs[0] for v in conv(a, b))
    y = tuple(u+v for u, v in zip(x, c))
    return x, y, tuple(v*refs[1] for v in conv(y, d))


def test():
    g, stages = mixed(*EXAMPLE)
    rng = Random(77001)
    examples = [(EXAMPLE, r) for r in product((-1, 0, 1), repeat=2)]
    for i in range(52):
        args = [tuple(F(rng.randint(-4, 4), 1+i % 3) for j in range(2))
                for _ in range(4)]
        examples.append((args, (1, 1)))
    for args, refs in examples:
        m, gates = mixed(*args, refs=refs)
        assert (g.edges, g.level, stages) == (m.edges, m.level, gates)
        x = first_arrivals(m.launch, m.edges, m.level)
        expected = direct(args, refs)
        for p in m.ports:
            assert all(x[i] == a*x[p[0]] for a, i in zip(SLOTS, p))
        assert tuple(cells(stage, x) for stage in gates) == expected
        assert views(expected[-1]) == tuple(reference_views(args, refs))
        if args == EXAMPLE:
            print("references", *refs, "cells", *expected[-1], "sum", sum(expected[-1]))
    print("all ports checked with unchanged wiring", len(examples))

    # No layer ordering is required by the all-site calculation.
    perm = list(range(len(g.launch)))
    rng.shuffle(perm)
    for a in [(1, 0), (0, 1), (2, -1)]:
        args = (a,) + EXAMPLE[1:]
        m, _ = mixed(*args)
        kicks = [0]*len(perm)
        for i, j in enumerate(perm):
            kicks[j] = m.launch[i]
        E = [(perm[j], perm[i]) for i, j in m.edges[::-1]]
        first = first_arrivals(m.launch, m.edges, m.level)
        for n, x in enumerate(evolve(kicks, E, 6), 1):
            for i, t in enumerate(m.level):
                if n == t:
                    assert first[i] == x[perm[i]]
        print("permuted full replay", a, *[x[perm[p[0]]] for p in stages[-1]])

    for a in [(1, 0), (0, 1), (2, -1)]:
        m, gates = mixed(a, (2, 1), (1, 1), (1, 1))
        z = first_arrivals(m.launch, m.edges, m.level)
        assert cells(gates[-1], z) == (5, 5)
    print("three starts give identical cells with final (1,1)")

    target = stages[-1][0][0]
    nominal = first_arrivals(g.launch, g.edges, g.level)
    edge = next((i, j) for i, j in g.edges if j == target and nominal[i])
    broken = first_arrivals(g.launch, [e for e in g.edges if e != edge], g.level)
    assert broken[target] != nominal[target]
    print("one missing link", broken[target], "expected", nominal[target])
    for q, beta in [(Q, 0), (Q, 2*BETA), (Q/2, BETA)]:
        z = first_arrivals(g.launch, g.edges, g.level, q, beta)
        val = z[target]
        assert val != nominal[target]
        print("q beta control", q, beta, "first component %.9g" % val)

    # The reference also reverses under global sign reversal.
    values = []
    for sign in (-1, 1):
        m = Circuit()
        h = m.multiply([(m.source(2*sign), m.source(3*sign))], m.source(sign))
        z = first_arrivals(m.launch, m.edges, m.level)
        values.append(z[h[0]])
    assert values == [-6, 6]
    print("global sign reversal", *values)


if __name__ == "__main__":
    test()
