"""Experiments on a continuously driven adder. Run with assertions enabled."""
from itertools import product
from random import Random

from bounded import edge_kick


# Each row describes one passive site. The nine sum sites are identical.
ROWS = ((0, 1, 2, 3),)*9 + ((0, 2), (1, 3))
QUIET = (0, 0, 0, 0)
CODE = {None: (0, 0), -1: (0, -1), 0: (1, -1), 1: (1, 0)}


def drive(symbols, delay=2, gain=5):
    """Process one wire. No access to the other senders or the positions."""
    prev = older = 0
    lag = [0]*delay
    for current in symbols:
        change = current - 2*prev + older
        yield gain*(change + lag.pop(0))
        lag.append(change)
        older, prev = prev, current


def run(frames, rows=ROWS, delay=2, gain=5, cap=20):
    m = len(frames[0])
    edges = [(i, m+j) for j, group in enumerate(rows) for i in group]
    x = [0]*(m+len(rows))
    v = x.copy()
    inputs = [drive(column, delay, gain) for column in zip(*frames)]
    for kicks in zip(*inputs):
        for i, kick in enumerate(kicks):
            v[i] += kick
        # As in bounded.integrate, every force uses the same snapshot.
        for i, j in edges:
            f = edge_kick(x[j]-x[i], 24, cap)
            v[i] += f
            v[j] -= f
        x = [a+b for a,b in zip(x,v)]
        yield tuple(x)


def check(frames, rows=ROWS):
    zero = (0,)*len(frames[0])
    prev = old = zero
    max_pos = 0
    for current, x in zip(frames, run(frames, rows)):
        send = tuple(5*(s-2*p+q) for s,p,q in zip(current,prev,old))
        read = tuple(sum(prev[i] for i in group) for group in rows)
        assert x == send+read
        max_pos = max(max_pos, max(map(abs,x)))
        old,prev = prev,current
    return max_pos


def local_test(degree, gain):
    # Positive sender. Negating every sign covers the negative sender.
    for a, b, c in product(range(2), repeat=3):
        intended = a-2*b+c
        source = gain*(a+c)-degree*b
        for others in range(-2,2):
            receiver = b+others
            if edge_kick(source-receiver, 24, 20) != intended:
                return False
    return True


def example():
    jobs = [(None,None), (0,0), (0,0), (None,None), (1,-1),
            (-1,-1), (1,0), (1,1), (None,None)]
    frames = [CODE[a]+CODE[b] for a,b in jobs]+[QUIET]*6
    states = list(run(frames))
    for (a,b), x in zip(jobs, states[1:]):
        total, plus, minus = x[4], x[-2], x[-1]
        assert total == plus+minus == (a or 0)+(b or 0)
        assert (plus-minus>0) == (a is not None or b is not None)
        print("inputs",a,b,"sum",total,"positive",plus,"negative",minus)
    assert not any(states[-1]+states[-2])
    assert all(not any(state) for state in states[-3:])


def control(frames, **settings):
    sequence = frames + [tuple(0 for _ in frames[0])]*8
    expected = [0]+list(map(sum,sequence))
    for i,x in enumerate(run(sequence, **settings)):
        value = x[len(frames[0])]
        if value != expected[i]:
            return i+1, value, expected[i]
    return None


def main():
    example()
    for k, lo, hi in [(0,0,2),(1,4,7),(2,9,12)]:
        for d in range(lo,hi+1):
            # On reachable gaps even removing the cubic term changes nothing.
            assert edge_kick(d,24,20) == (d+3)//6 == k
            assert edge_kick(-d,24,20) == -k
    print("Rounded linear control agrees at all reachable gaps")
    pairs = [(k,g) for k in range(1,41) for g in range(1,41) if local_test(k,g)]
    assert pairs == [(10,5)]
    print("degrees and gains in 1..40 passing the local test",pairs)
    words = list(product((0,1),(0,-1),(0,1),(0,-1)))
    # Include each length-three input block, with no reset between blocks.
    triples = [row for block in product(words, repeat=3) for row in block]
    assert check(triples) == 10
    rng = Random(8701)
    stream = [rng.choice(words) for _ in range(20000)]
    assert check(stream) == 10
    print("4096 triples and 20000 random frames passed")
    faults = [
        ("repeat early", [(1,0,0,0)], dict(delay=1)),
        ("repeat late", [(1,0,0,0)], dict(delay=3)),
        ("gain four", [(0,0,0,-1), QUIET, (0,0,0,-1)], dict(gain=4)),
        ("lose a sum site", [(0,-1,1,-1)], dict(rows=ROWS[1:])),
        ("extra sum site", [(0,0,0,-1), (0,-1,0,-1), (0,0,0,-1)], dict(rows=ROWS+(ROWS[0],))),
        ("three positives", [(1,0,0),(0,1,1),(1,0,0)], dict(rows=((0,1,2),)*10)),
    ]
    # External readout and the ability to drive the next site differ.
    # Add one resting site with all passive sites as its only neighbors.
    x = [0]*16
    v = [0]*16
    edges = [(i,4+j) for j,group in enumerate(ROWS) for i in group]
    edges += [(k,15) for k in range(4,15)]
    direct = run(stream)
    for kicks in zip(*(drive(col) for col in zip(*stream))):
        for i, a in enumerate(kicks):
            v[i] += a
        for i, j in edges:
            force = edge_kick(x[j]-x[i],24,20)
            v[i] += force
            v[j] -= force
        x = [a+b for a,b in zip(x,v)]
        assert tuple(x[:-1]) == next(direct) and x[-1] == 0
    print("All passive outputs together left an attached resting site still")
    for name, frames, opts in faults:
        fault = control(frames,**opts)
        assert fault is not None and fault[1] != fault[2]
        print(name,"first wrong (tick, actual, expected)",fault)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
