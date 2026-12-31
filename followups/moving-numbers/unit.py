"""Unit pulse experiment. Standard library only. All positions and impulses in grid units."""
from fractions import Fraction
from itertools import product
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions")

SLOTS = (1,)*16 + (-1,)*16 + (2,)*2 + (-2,)*2
CAP = 20*24
SIGNS = (-1, 1)


def h(m):
    k = min(abs(m), CAP)
    q, r = divmod(k*(2304+k*k), 13824)
    return (q + (2*r >= 13824)) * (-1 if m < 0 else 1)


def detector(d, kick=h, steps=4):
    y = 7*kick(24*d) + kick(-48*d)
    path = [y]
    for _ in range(steps):
        y = 3*kick(y)
        path.append(y)
    return path, kick(y)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def mult(x, y, r=1):
    return r*(x[0]*y[0]+x[1]*y[1]), r*(x[0]*y[1]+x[1]*y[0])


def gap(x):
    return x[0]-x[1]


def predict(args, side, ideal=False):
    a, b, c, d = args
    u = gap((a, b)[side])
    r = detector(u)[1]
    x = mult(a, b, 1 if ideal else r)
    y = add(x, c)
    v = gap((y, d)[side])
    s = detector(v)[1]
    return (x, y, mult(y, d, 1 if ideal else s)), (u, v), (r, s)


class Layout:
    def __init__(self, side):
        self.t = []
        self.edges = []
        self.ports = []
        self.inputs = tuple((self.port(), self.port()) for _ in range(4))
        a, b, c, d = self.inputs
        self.gaps = []
        self.units = []
        self.side = side
        x = self.convolve(a, b)
        y = tuple(self.linear(i, j) for i, j in zip(x, self.wait(c, self.t[x[0][0]])))
        z = self.convolve(y, d)
        self.stages = x, y, z
        self.ticks = self.t[z[0][0]]
        self.by_tick = [[] for _ in range(self.ticks+1)]
        for i, tick in enumerate(self.t):
            self.by_tick[tick].append(i)
        assert len(set(self.edges)) == len(self.edges)
        deg = [0]*len(self.t)
        for i, j in self.edges:
            deg[i] += 1
            deg[j] += 1
        self.max_degree = max(deg)

    def node(self, parents):
        tick = 1+self.t[parents[0]] if parents else 1
        k = len(self.t)
        self.t.append(tick)
        for i in parents:
            assert self.t[i]+1 == tick
            self.edges.append((i, k))
        return k

    def port(self, links=lambda a: ()):
        p = tuple(self.node(links(a)) for a in SLOTS)
        self.ports.append(p)
        return p

    @staticmethod
    def tap(p, s):
        i, j = (0, 34) if s > 0 else (16, 32)
        return p[i:i+8*abs(s)]+p[j:j+abs(s)]

    def linear(self, a, b=None, sign=1):
        return self.port(lambda k: self.tap(a, k) + (self.tap(b, k*sign) if b else ()))

    def wait(self, pair, target):
        while self.t[pair[0][0]] < target:
            pair = tuple(self.linear(p) for p in pair)
        assert self.t[pair[0][0]] == target
        return pair

    def unit(self, pair):
        z = self.linear(*pair, sign=-1)
        self.gaps.append(z)
        banks = {}
        for s in SIGNS:
            taps = self.tap(z, s)
            sources = taps[1:]  # delete one of the eight small taps
            for count in (3, 3, 3, 3, 48):
                sources = tuple(self.node(sources) for _ in range(count))
            banks[s] = sources
        p = self.port(lambda k: banks[1 if k > 0 else -1][:24*abs(k)])
        self.units.append(p)
        return p

    def convolve(self, a, b):
        r = self.unit((a, b)[self.side])
        target = max(self.t[r[0]], self.t[a[0][0]], self.t[b[0][0]])
        while self.t[r[0]] < target:
            r = self.linear(r)
        a, b = self.wait(a, target), self.wait(b, target)
        out = []
        for j in (0, 1):
            banks = {}
            for s in SIGNS:
                banks[s] = tuple(self.node(self.tap(a[i], s*u)
                                            + self.tap(b[j ^ i], v)
                                            + self.tap(r, u*v))
                                 for _ in range(2) for i in range(2)
                                 for u, v in product(SIGNS, repeat=2))
            out.append(self.port(lambda k: banks[1 if k > 0 else -1][:8*abs(k)]))
        return tuple(out)

    def run(self, args):
        kicks = [0]*len(self.t)
        for pair, values in zip(self.inputs, args):
            for p, x in zip(pair, values):
                for i, m in zip(p, SLOTS):
                    kicks[i] = m*x*24
        assert sum(kicks) == 0
        launched = kicks[:]
        seen = [0]*len(kicks)
        history = []
        for n, positions in enumerate(integrate(kicks, self.edges, self.ticks), 1):
            for i in self.by_tick[n]:
                seen[i] = positions[i]
            if n < self.ticks:
                assert all(positions[i] == 0 for i in self.by_tick[n+1])
            history.append(positions)
        first = launched
        for i, j in self.edges:
            first[j] += h(first[i])
        assert seen == first
        for p in self.ports:
            assert all(seen[i] == m*seen[p[0]] for i, m in zip(p, SLOTS))
        def read(p):
            z, rem = divmod(seen[p[0]], 24)
            assert not rem
            return z
        measured = (tuple(tuple(map(read, p)) for p in self.stages),
                    tuple(map(read, self.gaps)), tuple(map(read, self.units)))
        assert measured == predict(args, self.side)
        return measured, history


TABLE = tuple(h(i) for i in range(-CAP, CAP+1))


def integrate(v, edges, ticks):
    x = [0]*len(v)
    for _ in range(ticks):
        for i, j in edges:
            m = x[j]-x[i]
            k = TABLE[0] if m < -CAP else TABLE[-1] if m > CAP else TABLE[m+CAP]
            v[i] += k
            v[j] -= k
        x = [a+b for a, b in zip(x, v)]
        assert sum(v) == sum(x) == 0
        yield x


def quotient_comparison():
    # Algebra only. No bounded graph or rounding is claimed in this comparison.
    def packet(ab, r):
        return tuple(x*r for x in ab), r

    def join(left, right, times):
        (x, r), (y, s) = left, right
        if times:
            z = mult(x, y, r)
        else:
            z = tuple(a*s*r+b*r*r for a, b in zip(x, y))
        return z, r*r*s

    args = ((1, 0), (2, 1), (1, 1), (2, 0))
    scales = (-2, -1, 1, 2, Fraction(1, 3))
    example = None
    count = 0
    for factors in product(scales, repeat=4):
        a, b, c, d = map(packet, args, factors)
        p = join(a, b, True)
        q = join(p, c, False)
        t = join(q, d, True)
        for (x, r), desired in zip((p, q, t), ((2, 1), (3, 2), (6, 4))):
            assert tuple(Fraction(i, r) for i in x) == desired
        if factors == (1, 1, 1, -2):
            example = t
            assert sum(t[0]) == -20
        count += 1
    print('quotient comparison, algebra only', count, 'example', example)


def main():
    print('gap | first grid value, then four steps | unit')
    for d in range(-5, 6):
        seq, r = detector(d)
        print(d, '|', *seq, '|', r)
        if abs(d) <= 4:
            assert r == (d > 0)-(d < 0)
    assert detector(5)[1] == -1
    short = detector(2, steps=3)[1]
    assert short == 2
    def smooth(m):
        return Fraction(m*(2304+m*m), 13824)
    smooth_unit = detector(2, smooth)[1]
    assert smooth_unit != 1
    print('gap 2, one step short', short, 'without rounding %.9f' % smooth_unit)

    zero = (0, 0)
    choices = [p for p in product(range(-2, 3), repeat=2) if gap(p) > 0 or p == zero]
    example = ((1, 0), (2, 1), (2, 0), (2, 0))
    neg = tuple((-x, -y) for x, y in example)
    for side in (1, 0):
        layout = Layout(side)
        print('extract from', ('left', 'right')[side], 'sites', len(layout.t),
              'edges', len(layout.edges), 'degree', layout.max_degree,
              'unit ticks', *[layout.t[p[0]] for p in layout.units],
              'handoffs', *[layout.t[p[0][0]] for p in layout.stages])
        eligible = []
        for args in product(choices, repeat=4):
            ideal, gaps, _ = predict(args, side, True)
            if max(gaps) > 4:
                continue
            got = predict(args, side)[0]
            assert got == ideal
            assert all(gap(p) > 0 or p == zero for p in got)
            eligible.append(args)
        print('arithmetic checks inside guarantee', len(eligible), 'of', len(choices)**4)
        if side == 1:
            assert len(eligible) == len(choices)**4
        special = [example, (zero,)*4, ((1, -1), (1, 0), zero, (2, -2)),
                   ((2, -2), (1, 0), zero, (2, -2)), (example[0], zero, example[2], zero)]
        if side == 1:
            special.extend([((2, -1),)+example[1:], ((2, -2),)*4])
        rng = Random(80031)
        random_cases = rng.sample(eligible, 12)
        if side == 1:
            any_pair = list(product(range(-2, 3), repeat=2))
            total = 0
            for args in product(any_pair, choices, any_pair, choices):
                stages, _, refs = predict(args, side)
                assert stages == predict(args, side, True)[0]
                total += 1
            assert total == 75625
            print('arithmetic checks with unrestricted A and C', total)
            special += [(a, (2, 1), (1, 1), (2, 0)) for a in ((1, 0), (0, 1), (2, -1))]
            special.append(((0, -2), (-1, -2), (1, 0), (1, 0)))
            random_cases.append(tuple(rng.choice(pool) for pool in (any_pair, choices, any_pair, choices)))
        cases = special + random_cases
        for i, args in enumerate(cases):
            result, snapshots = layout.run(args)
            assert result[0] == predict(args, side, True)[0]
            if i < len(special):
                print('full', args, 'gaps', result[1], 'references', result[2],
                      'cells', result[0], 'sums', tuple(map(sum, result[0])))
            if i == 0:
                other, backwards = layout.run(neg)
                assert all(x == -y for a, b in zip(snapshots, backwards) for x, y in zip(a, b))
                print('global reversal exact on all sites and ticks', other)
        print('full tests in range', len(cases))
        if side:
            bad = [(example[0], b)+example[2:] for b in [(1, 2), (1, 1)]]
        else:
            bad = [((2, -1),)+example[1:]]
        for args in bad:
            actual, _ = layout.run(args)
            expected = predict(args, side, True)[0]
            assert expected != actual[0]
            print('control', args, 'gaps', actual[1], 'references', actual[2],
                  'cells', actual[0], 'wanted', expected)


    quotient_comparison()


if __name__ == '__main__':
    main()
