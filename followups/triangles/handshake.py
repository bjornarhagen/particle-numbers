"""One transaction at a time. Each of the 68 local cell updates is atomic.

Data use the unchanged detector, copies and prefixes in cells.py. The separate
control plane has one epoch bit per cell and one common external request bit.
"""
import random
import numpy as np
from cells import Network, SIZE
from tests import valid_grid, matches, ONE

LAYERS = [(-1,-2),(-1,0),(-2,0),(1,2)]
TOTAL = SIZE*len(LAYERS)
SINK = tuple(range(TOTAL-3,TOTAL))


def parents(n):
    g, i = divmod(n,SIZE)
    b = g*SIZE
    if i < 14:
        side, k = divmod(i,7)
        if k < 3:
            src = LAYERS[g][side]
            # -1 is the single common input tag for both external ports.
            edges = [-1] if src<0 else [SIZE*src+14+j for j in (k,(k+1)%3)]
            return edges+([n-1] if k else [])
        return {3:[n-1],4:[n-1],5:[n-2],6:[n-2,n-1]}[k]
    # Include all nonconstant carrier arrows used by the local contact.
    j = i-14
    return [b+offset+4+r for offset in (0,7) for r in (j,(j-1)%3) if r]


IN = [parents(i) for i in range(TOTAL)]
assert all(0 <= max(row) < i or max(row)==-1 for i,row in enumerate(IN))
ancestors = set(SINK)
for i in reversed(range(TOTAL)):
    if i in ancestors:
        ancestors.update(IN[i])
assert ancestors==set(range(-1,TOTAL))


class Controller:
    def __init__(self, batch, seed):
        self.net = Network(LAYERS,batch,np.random.default_rng(seed))
        self.mark = [0]*(TOTAL+1)  # common request at index -1
        self.writes = 0

    def done(self):
        return all(self.mark[j]==self.mark[-1] for j in SINK)

    def request(self,signals):
        assert self.done()
        self.signals = signals
        self.mark[-1] ^= 1
        self.writes = 0

    def offer(self,i):
        tag = 1-self.mark[i]
        if all(self.mark[j]==tag for j in IN[i]):
            self.net.event(i,self.signals)
            self.mark[i] = tag
            self.writes += 1

    def consume(self):
        assert self.done()
        return self.net.arrows()


def main():
    gen = random.Random(9124)
    rng = np.random.default_rng(22101)
    g,bits = valid_grid()
    ctl = Controller(16,726)
    offers = []
    for frame in range(128):
        ij = rng.integers(0,len(g),size=(2,16))
        inputs = (g[ij]+2*rng.integers(0,15,size=(2,16,1))) % 30
        ctl.request(inputs)
        attempts = 0
        while not ctl.done():
            # A scheduler with delays and repeats. No layer barrier.
            ctl.offer(gen.randrange(TOTAL))
            attempts += 1
            assert attempts < 100000
        z = ctl.consume()
        assert matches(z,bits[ij[0]]^bits[ij[1]]).all()
        assert ctl.writes==TOTAL and len(set(ctl.mark))==1
        offers.append(attempts)
    print("XOR frames x parallel inputs",len(offers),16,"correct",len(offers)*16)
    print("successful writes per frame",TOTAL,"offers min/max",min(offers),max(offers))
    # Withhold P3 on the left of the first gate, then offer it.
    same = [ONE[None],ONE[None]]
    ctl = Controller(1,13)
    ctl.request(same)
    for _ in range(100):
        for i in range(TOTAL):
            if i!=2:
                ctl.offer(i)
    assert not ctl.done()
    for i in range(TOTAL):
        ctl.offer(i)
    assert ctl.done() and matches(ctl.consume(),[0]).all()
    print("blocked dependency stalls completion, release recovers")
    # A corrupt tag lets an old first-gate P3 pass as fresh.
    ctl = Controller(1,13)
    ctl.net.state[0][2] = 2
    ctl.mark[2] = 1
    ctl.request(same)
    for i in range(TOTAL):
        ctl.offer(i)
    z = ctl.consume()
    assert matches(z,[1]).all() and ctl.writes==TOTAL-1
    print("corrupt control bit acknowledged a wrong XOR",z[0].tolist())
    print("parent tag connections",sum(len(row) for row in IN),
          "across the entire circuit, max per cell",max(map(len,IN)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    main()
