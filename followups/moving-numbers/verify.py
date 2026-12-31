"""Experimental clocked arithmetic. Python 3.9+, standard library, no files written.

Each edge applies equal and opposite forces. The simulation receives a graph,
a launch vector and a step count. It has no arithmetic instruction stream.
"""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

SIGNS = (-1, 1)
# Signed amplitudes and multiplicities in a single scalar port.
SLOTS = (1,) * 16 + (-1,) * 16 + (2,) * 2 + (-2,) * 2
Q, BETA = F(1, 6), F(1, 4)


class Circuit:
    """Only the launch vector depends on the input values."""

    def __init__(self):
        self.launch = []
        self.edges = []
        self.level = []
        self.ports = []

    def site(self, tick, parents=(), kick=0):
        i = len(self.launch)
        self.launch.append(kick)
        self.level.append(tick)
        assert len(set(parents)) == len(parents)
        for j in parents:
            assert self.level[j] == tick - 1
            self.edges.append((j, i))
        return i

    def port(self, create):
        p = tuple(create(a) for a in SLOTS)
        self.ports.append(p)
        return p

    def source(self, value):
        return self.port(lambda a: self.site(1, kick=a * value))

    @staticmethod
    def tap(p, a):
        # Eight pulses at +x and one at -2x give a unit copy.
        # Reverse signs for a negative copy. Double the count for gain two.
        n = abs(a)
        assert n in (1, 2)
        i, j = (0, 34) if a > 0 else (16, 32)
        return p[i:i+8*n] + p[j:j+n]

    def linear(self, *ports):
        # Use distinct physical operands, duplicating one first if needed.
        tick = self.level[ports[0][0]] + 1
        return self.port(lambda a: self.site(
            tick, tuple(i for p in ports for i in self.tap(p, a))))

    def wait(self, p, steps):
        for _ in range(steps):
            p = self.linear(p)
        return p

    def multiply(self, pairs, reference):
        # A dot product with a common moving reference, over two layers.
        tick = self.level[reference[0]] + 1
        centers = {1: [], -1: []}
        for sign in SIGNS:
            for left, right in pairs:
                for copy in range(2):
                    for u, v in product(SIGNS, repeat=2):
                        inputs = (self.tap(left, sign*u) + self.tap(right, v)
                                  + self.tap(reference, u*v))
                        centers[sign].append(self.site(tick, inputs))

        def output(a):
            bank = centers[1 if a > 0 else -1]
            parents = tuple(i for j, i in enumerate(bank) if j % 8 < 4*abs(a))
            return self.site(tick + 1, parents)

        return self.port(output)

    def pair(self, values):
        return tuple(self.source(x) for x in values)

    def convolve(self, a, b, r):
        return tuple(self.multiply([(a[i], b[(j-i) % 2]) for i in range(2)], r)
                     for j in range(2))

    def delay_pair(self, pair, steps):
        return tuple(self.wait(p, steps) for p in pair)


def mixed(a, b, c, d, refs=(1, 1)):
    g = Circuit()
    x, y, z, w = [g.pair(values) for values in (a, b, c, d)]
    r, s = map(g.source, refs)
    xy = g.convolve(x, y, r)
    total = tuple(g.linear(i, j) for i, j in zip(xy, g.delay_pair(z, 2)))
    result = g.convolve(total, g.delay_pair(w, 3), g.wait(s, 3))
    return g, (xy, total, result)


def evolve(kicks, edges, ticks, q=Q, beta=BETA):
    """All sites, all ticks, including feedback and motion after first arrival."""
    x = [0] * len(kicks)
    old = [-v for v in kicks]
    for n in range(1, ticks + 1):
        new = [2*a - b for a, b in zip(x, old)]
        for i, j in edges:
            z = x[j] - x[i]
            if z:
                push = q * z * (1 + beta*z*z)
                new[i] += push
                new[j] -= push
        assert sum(new) == n*sum(kicks)
        old, x = x, new
        yield x


def first_arrivals(kicks, edges, levels, q=Q, beta=BETA):
    """Exact first-arrival reduction for a layered graph, independent of gate labels."""
    x = list(kicks)
    incoming = [[] for _ in kicks]
    for i, j in edges:
        assert levels[j] == levels[i] + 1
        incoming[j].append(i)
    for i, neighbors in enumerate(incoming):
        if levels[i] == 1:
            continue
        assert kicks[i] == 0 and all(j < i for j in neighbors)
        x[i] = q * sum(x[j] + beta*x[j]**3 for j in neighbors)
    return x


def cells(packet, x):
    out = tuple(x[p[0]] for p in packet)
    for value, p in zip(out, packet):
        assert all(x[i] == scale*value for scale, i in zip(SLOTS, p))
    return out


def views(pair):
    a, b = pair
    return a+b, a-b


def reference_views(args, refs=(1, 1)):
    for a, b, c, d in zip(*map(views, args)):
        yield (a*b*refs[0] + c)*d*refs[1]


EXAMPLE = ((1, 0), (2, 1), (1, 1), (2, 0))


def demo(args=EXAMPLE, verbose=True):
    g, stages = mixed(*args)
    first = first_arrivals(g.launch, g.edges, g.level)
    assert views(cells(stages[-1], first)) == tuple(reference_views(args))
    if verbose:
        print("sites", len(g.launch), "edges", len(g.edges))
    for t, x in enumerate(evolve(g.launch, g.edges, 6), 1):
        for i, level in enumerate(g.level):
            if t < level:
                assert x[i] == 0
            elif t == level:
                assert x[i] == first[i]
        if verbose:
            print("tick", t, "peak absolute position %.5g" % max(map(abs, x)))
        if t in (3, 4, 6):
            a, b = cells(stages[(3, 4, 6).index(t)], x)
            if verbose:
                print("cells", a, b, "sum", a+b, "difference", a-b)
    return cells(stages[-1], x)


if __name__ == "__main__":
    assert demo() == (6, 4)
    for a in [(1, 0), (0, 1), (2, -1)]:
        args = (a,) + EXAMPLE[1:]
        g, stages = mixed(*args)
        y = cells(stages[-1], first_arrivals(g.launch, g.edges, g.level))
        assert views(y) == tuple(reference_views(args))
        print("input", a, "output", *y, "views", *views(y))
