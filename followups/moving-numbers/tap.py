"""Adding a reciprocal listener to a running adder. Standard library only."""
from itertools import product
from random import Random

from bounded import edge_kick
from stream import CODE, ROWS, QUIET, run


WORDS = tuple(product((0, 1), (0, -1), (0, 1), (0, -1)))
MASKS = tuple(tuple(i for i in range(4) if m >> i & 1) for m in range(16))
INITIAL = ((),)


def impulses(column, weights):
    """Causal filter on one wire, zero before its first symbol."""
    a, b, c = weights
    p = q = g1 = g2 = 0
    for s in column:
        g = a*s + b*p + c*q
        yield g - 2*g1 + g2
        p, q, g1, g2 = s, p, g, g1


def motion(frames, taps=INITIAL, switches=None, weights=(5,0,6)):
    # Keep the extra sites in the graph even when their edge lists are empty.
    # Index n denotes an update from tick n to tick n+1.
    x = [0]*(4+len(ROWS)+len(taps))
    v = x[:]
    drives = [impulses(col, weights) for col in zip(*frames)]
    for n, kicks in enumerate(zip(*drives)):
        if switches and n in switches:
            taps = switches[n]
            assert 4+len(ROWS)+len(taps) == len(x)
        for i, value in enumerate(kicks):
            v[i] += value
        for j, links in enumerate(ROWS+taps, 4):
            for i in links:
                force = edge_kick(x[i]-x[j], 24, 20)
                v[j] += force
                v[i] -= force
        x = [p+w for p,w in zip(x,v)]
        yield tuple(x)


def check(frames, initial, changes=None, weights=(5,0,6)):
    a,b,c = weights
    taps = initial
    prev = old = QUIET
    count = 0
    for n,x in enumerate(motion(frames,initial,changes,weights)):
        if changes and n in changes:
            taps = changes[n]
        for i,k in enumerate(frames[n]):
            degree = 10 + sum(i in row for row in taps)
            assert degree <= 11
            assert x[i] == a*k + (b-degree)*prev[i] + c*old[i]
        assert x[4:] == tuple(sum(prev[i] for i in row) for row in ROWS+taps)
        prev,old = frames[n],prev
        count += 1
    assert count==len(frames)


def admissible(weights, degrees):
    a,b,c = weights
    for (s,p,q), degree, rest in product(product((0,1), repeat=3),degrees,range(-2,2)):
        y = p+rest
        x = a*s+(b-degree)*p+c*q
        if edge_kick(x-y, 24, 20) != s-2*p+q:
            return False
    return True


def example():
    plus = CODE[1]+CODE[-1]
    minus = CODE[-1]+CODE[1]
    jobs = [plus, minus, CODE[0]+CODE[0], QUIET] + [QUIET]*4
    tap = ((0,1),)
    ordinary = list(motion(jobs))
    watched = list(motion(jobs,tap))
    assert all(a[4:15]==b[4:15] for a,b in zip(ordinary,watched))
    assert any(a[:4]!=b[:4] for a,b in zip(ordinary,watched))
    for n,(row,a,b) in enumerate(zip(jobs,ordinary[1:],watched[1:]),2):
        if n<=5:
            print("tick",n,"word",row,"sum,+,-",b[4],b[13],b[14],
                  "listener",b[15],"sender change",tuple(y-x for x,y in zip(a[:4],b[:4])))
    assert watched[1][4:15]==watched[2][4:15]
    assert [state[15] for state in watched[1:3]]==[1,-1]
    assert not any(watched[-1]+watched[-2])


def switches_test():
    rng = Random(8804)
    seq = []
    plan = {}
    now = ()
    for _ in range(400):
        nxt = rng.choice(MASKS)
        turning = set(now)^set(nxt)
        # Require silence only on changed wires, only at n-3 and n-2.
        for _ in range(2):
            word = rng.choice(WORDS)
            seq.append(tuple(0 if i in turning else s for i,s in enumerate(word)))
        seq.append(rng.choice(WORDS))
        plan[len(seq)] = (nxt,)
        now = nxt
        seq.extend(rng.choice(WORDS) for _ in range(4))
    check(seq, INITIAL, plan)
    print("scheduled changes",len(plan),"frames",len(seq))


def first_wrong(frames, taps, changes=None, weights=(5,0,6)):
    frames = list(frames)+[QUIET]*8
    prev = QUIET
    for t,x in enumerate(motion(frames,taps,changes,weights),1):
        if x[4]!=sum(prev):
            return t,x[4],sum(prev)
        prev=frames[t-1]


def main():
    example()
    weights = [(5,0,6),(6,0,5)]
    for degrees,expected in [((10,11),weights),((10,11,12),[])]:
        good = [w for w in product(range(11), range(-5,6), range(11))
                if admissible(w,degrees)]
        assert good==expected
        print("degrees",degrees,"weights",good)
    seq=[frame for group in product(WORDS,repeat=3) for frame in group]
    for w in weights:
        for mask in MASKS:
            check(seq,(mask,),weights=w)
    check(seq,((0,1),(2,3)))
    print("4096 blocks, 16 subsets, two drives, disjoint listeners passed")
    assert all(a==b[:15] for a,b in zip(run(seq),motion(seq,weights=(5,0,5))))
    switches_test()
    a,b,c = CODE[1]+CODE[None], CODE[1]+CODE[1], CODE[None]+CODE[1]
    failures = {
        "old drive, one extra load": first_wrong([a,b,a], ((0,),),weights=(5,0,5)),
        "two extra loads on the same wire": first_wrong([b], ((0,),(0,))),
        "two latest slots silent, wrong connection time": first_wrong(
            [a,QUIET,QUIET,c], INITIAL, {3:((0,),)}),
        "disconnect while loaded": first_wrong([a], ((0,),), {3:INITIAL}),
    }
    assert list(failures.values())==[(4,0,1),(3,-1,0),(6,-1,0),(7,1,0)]
    for name,fail in failures.items():
        print(name,"first sum error (tick, actual, expected)",fail)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    main()
