"""Experimental streaming bit products. Python 3.12, no files written."""
from itertools import product
from random import Random
from bounded import edge_kick

if not __debug__:
    raise SystemExit("Run with assertions enabled")


def force(gap):
    return edge_kick(gap, 24, 20)


def linear(gap):
    # Rounded linear comparison, ties never occur on this lattice.
    return (gap+2)//5


BANKS = ((0, 1), (1, -1), (1, -1), (2, 1))
# After two outputs, each bank has two mixers and four externally driven sites.
BASES = [2+6*j for j in range(4)]
DRIVEN = [r+k for r in BASES for k in (2, 3, 4, 5)]
EDGES = [(r+j, neighbor) for r in BASES for j in (0, 1)
         for neighbor in (j, r+2, r+3+j, r+5)]
assert len(EDGES) == len(set(EDGES)) == 32


def at(seq, t):
    return seq[t] if 0 <= t < len(seq) else 0


def left(seq, t):
    # Only A, from the current input back six slots at most.
    a, b, c, d, e = (at(seq, t-j) for j in range(5))
    second = b-2*c+d
    fourth = a-4*b+6*c-4*d+e
    return 6*second+10*fourth, 4*second+c-1


def right(seq, t):
    # Only B, including the two constant bias contributions.
    a, b, c, d, e = (at(seq, t-j) for j in range(5))
    second = b-2*c+d
    fourth = a-4*b+6*c-4*d+e
    g = 9*second+10*fourth+c
    return g, 1-g


def drive(a, b, t):
    kicks = [0]*26
    for r, (delay, sign) in zip(BASES, BANKS):
        ua, us = left(a, t-delay)
        ub, uw = right(b, t-delay)
        kicks[r+2:r+6] = [sign*k for k in (ua, ub, uw, us)]
    return kicks


def advance(p, x, kicks, edges=EDGES, rule=force):
    y = [2*u-v+j for u, v, j in zip(x, p, kicks)]
    for i, j in edges:
        k = rule(x[j]-x[i])
        y[i] += k
        y[j] -= k
    return y


def idle():
    x = [0, 0]
    for _, sign in BANKS:
        # X0,X1,U,V0,V1,S in the local orientation.
        x.extend(sign*u + int(sign<0) for u in (0, 2, 1, 1, 8, -1))
    return x


def prepare():
    # Derive a fixed four-tick startup script without any input sequence.
    # It is optional. Ordinary tests start at the stationary biased state.
    p, x = [0]*26, [0]*26
    initial = idle()
    script = []
    for k in range(4):
        target = initial[:] if k >= 2 else [0]*26
        if k < 2:
            for r in BASES:
                for j in (0, 1):
                    m = initial[r+j]
                    target[r+3+j] = 1 + (5 if k == 0 else -4)*m
        free = advance(p, x, [0]*26)
        impulse = [0]*26
        for i in DRIVEN:
            impulse[i] = target[i] - free[i]
        script.append(impulse)
        p, x = x, advance(p, x, impulse)
    assert p == x == initial
    return script


def expected(a, b, t):
    # Proof invariant used by the checker only. The drive never calls it.
    r, s = at(a, t-3), at(b, t-3)
    x = [r*s, r*(1-s)]
    for d, sign in BANKS:
        k = t-2-d
        u, v = at(a, k), at(b, k)
        du = at(a, k+1) - 2*u + at(a, k-1)
        dv = at(b, k+1) - 2*v + at(b, k-1)
        row = [2*(u+v), 2*(u+1-v), 1+2*u+10*du,
               1+7*v+10*dv, 1+7*(1-v)-10*dv, 4*u-1]
        x.extend(sign*w + int(sign<0) for w in row)
    return x


def exhaustive():
    peak = [0]*4
    for row in product((0, 1), repeat=14):
        a, b = row[:7], row[7:]
        p, x = expected(a, b, 5), expected(a, b, 6)
        kicks = drive(a, b, 6)
        y = expected(a, b, 7)
        assert y == advance(p, x, kicks)
        assert y == advance(p, x, kicks, rule=linear)
        assert sum(y) - 2*sum(x) + sum(p) == sum(kicks)
        for i, j in EDGES:
            assert force(x[j]-x[i]) == linear(x[j]-x[i])
        peaks = (max(map(abs, x)), max(abs(u-v) for u,v in zip(p,x)),
                 max(map(abs, kicks)), max(abs(x[j]-x[i]) for i,j in EDGES))
        peak = list(map(max, peak, peaks))
    print('Exact transitions', 2**14, 'max position, speed, kick, gap', *peak)


def run(a, b, fault=None):
    assert len(a) == len(b)
    p = x = idle()
    if fault == 'no preparation':
        p = x = [0]*26
    edges = EDGES
    if fault == 'no support':
        edges = [e for e in EDGES if e[1] not in [r+5 for r in BASES]]
    for t in range(len(a)+8):
        kicks = drive(a, b, t)
        if fault == 'no bias':
            kicks = [u-v for u,v in zip(kicks, drive([], [], t))]
        if fault == 'one bank late':
            kicks[10:14] = drive(a,b,t-1)[10:14]
        p, x = x, advance(p, x, kicks, edges)
        goal = expected(a, b, t+1)
        if fault and x[:2] != goal[:2]:
            return (t+1, x[:2], goal[:2])
        if not fault:
            assert x == goal
    if not fault:
        assert p == x == idle()
    return None


def signed(n):
    # Four copies of a bit circuit, with two positive products sharing
    # one passive endpoint and two negative products sharing another.
    rng = Random(8841)
    inputs = list(product((-1, 0, 1), repeat=2))
    pairs = inputs + [rng.choice(inputs) for _ in range(n)] + [(0, 0)]*8
    seqs = [([int(a==i) for a,_ in pairs], [int(b==j) for _,b in pairs])
            for i,j in ((1,1),(-1,-1),(1,-1),(-1,1))]
    def index(k, i):
        return k//2 if i == 0 else 2+25*k+(i-1)
    edges = [(index(k,i),index(k,j)) for k in range(4) for i,j in EDGES]
    assert len(edges) == len(set(edges)) == 128
    p = x = [0,0]+idle()[1:]*4
    for t in range(len(pairs)):
        kicks = [0,0]
        for a,b in seqs:
            kicks.extend(drive(a,b,t)[1:])
        p,x = x,advance(p,x,kicks,edges)
        a,b = pairs[t-2] if t>=2 else (0,0)
        assert x[0] == int(a*b>0) and x[1] == int(a*b<0)
        assert x[0] - x[1] == a*b
    assert p == x == [0,0]+idle()[1:]*4
    print('Signed streams',len(pairs)-8,'sites',len(x),'edges',len(edges))


def local():
    # Mixer-to-output kick remains the same even with another binary
    # output on the receiving side. This permits disjoint terms to share.
    for orientation, u, w, y in product((1,-1),(0,1),(0,1),(0,1)):
        x = int(orientation<0)+orientation*2*(u+w)
        assert force(x-y) == linear(x-y) == orientation*u*w
        assert force(4*u-1-2*(u+w)) == -(1-u)*w
    for k in range(-4,5):
        for w in (0,1):
            assert force(1+5*k-2*w) == linear(1+5*k-2*w) == k
    print('All local transfer identities passed')


def main():
    script = prepare()
    print('Startup kicks on driven sites')
    for row in script:
        print(*(row[i] for i in DRIVEN))
    local()
    exhaustive()
    rng = Random(8811)
    frames = list(product((0,1),repeat=2))
    pairs = [row for block in product(frames,repeat=4) for row in block]
    pairs += [rng.choice(frames) for _ in range(20000)]
    a,b = zip(*pairs)
    run(a,b)
    print('Successive bit jobs',len(pairs),'all sites verified')
    for fault in ('no preparation','no support','no bias','one bank late'):
        witness = run([1,0,0,1,1], [1,1,0,0,1], fault)
        assert witness is not None
        print(fault,'first wrong tick, pair, expected',witness)
    signed(5000)


if __name__ == '__main__':
    main()
