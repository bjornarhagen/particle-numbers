"""Local overwrite dynamics. A direction u is the complex unit exp(2*pi*i*u/30).

The simulation batches independent trials along axis 0. Ports are triples of
directions. Interior P,J,X store cube-root indices, not wire labels. Output
cells store directions in thirtieths, allowing a transient minus-one arrow.
There is no winding routine or truth table here.
"""
import numpy as np

# On either track the seven locations in dependency order are
# P1 P2 P3 J1 J2 X1 X2. The last three cells are W0 W1 W2.
SIZE = 17


def cuts(edge, wire, early):
    i, j = edge, (edge+1) % 3
    d = 10 if early else 0
    raw = (wire[:,j]-d*j) % 30 - (wire[:,i]-d*i) % 30
    value = (raw < -15).astype(np.int16) - (raw > 15)
    return value, abs(raw) == 15


def ctr(k):
    return (k+1) % 3-1


def contact(u, v, prev_u, prev_v, variant="nominal"):
    # Centered site and incoming step in units of one third.
    p, q = ctr(u-prev_u), ctr(v-prev_v)
    u, v = ctr(u), ctr(v)
    passed = 2*abs(p*v-q*u) < 3
    left = abs(p) >= abs(q)
    if variant == "slow":
        left = ~left
    val, speed = np.where(left,u,v), np.where(left,p,q)
    oriented = np.where(speed < 0,-val,val)
    if variant == "unsigned":
        oriented = val
    if variant == "bypass":
        passed = True
    return np.where(passed,(oriented % 3)*10,15)


def stale(batch, rng):
    s = rng.integers(0,3,size=(SIZE,batch),dtype=np.int16)
    s[14:] = rng.choice([0,10,20,15],size=(3,batch))
    return s


def output(s):
    return s[14:17].T


def target(i, s, left, right, early=False, variant="nominal"):
    """A single cell samples only its parents at this event."""
    if i < 14:
        side, k = divmod(i,7)
        base = side*7
        if k < 3:
            c, tie = cuts(k, right if side else left, early)
            parent = s[i-1] if k else (0 if early else -1)
            # At an ambiguous transient do not invent a cut. A permanently
            # ambiguous external wire is outside the interface.
            return np.where(tie,s[i],(parent+c) % 3)
        if k in (3,4):
            return s[i-1]
        if k == 5:
            return s[base+3]  # X0 fixed at 1, phase code 0
        return (s[base+4]+s[base+5]) % 3
    j = i-14
    anchor = np.zeros_like(s[0])
    x = (anchor,s[5],s[6])
    y = (anchor,s[12],s[13])
    return contact(x[j],y[j],x[j-1],y[j-1],variant)


def tick(s, left, right, early=False, variant="nominal"):
    return np.stack([target(i,s,left,right,early,variant) for i in range(SIZE)])


def run(left, right, early=False, variant="nominal"):
    s = np.zeros((SIZE,len(left)), dtype=np.int16)
    for _ in range(7):
        s = tick(s,left,right,early,variant)
    return output(s).copy()


class Network:
    """Acyclic topology. Negative sources refer to external wire ports."""
    def __init__(self, topology, batch, rng):
        self.parents = list(topology)
        for g, pair in enumerate(topology):
            assert all(src < g for src in pair)
        self.state = [stale(batch,rng) for _ in self.parents]

    def wire(self, src, external):
        return external[-1-src] if src < 0 else output(self.state[src])

    def arrows(self, gate=-1):
        return output(self.state[gate]).copy()

    def event(self, which, external):
        gate, i = divmod(int(which),SIZE)
        l,r = (self.wire(j,external) for j in self.parents[gate])
        s = self.state[gate]
        s[i] = target(i,s,l,r)

    def sweep(self, order, external):
        for which in order:
            self.event(which,external)

    def parallel(self, external):
        updates = []
        for k, pair in enumerate(self.parents):
            l,r = (self.wire(j,external) for j in pair)
            updates.append(tick(self.state[k],l,r))
        self.state = updates


class Balanced:
    """Separate timed pipeline. One call accepts one simultaneous input frame.

    Delay edge c1 by one, c2 by two and carrier X1 by one on each track.
    Outside the stated interface ties may corrupt the data. A sampled
    ambiguous edge here is rejected at entry.
    """
    def __init__(self,batch):
        self.s = np.zeros((SIZE,batch),np.int16)
        self.delay = np.zeros((2,4,batch),np.int16)

    def push(self,left,right):
        s = self.s
        new = np.empty_like(s)
        next_delay = np.empty_like(self.delay)
        for side,wire in enumerate((left,right)):
            b = 7*side
            old = self.delay[side]
            c = []
            for k in range(3):
                val,tie = cuts(k,wire,False)
                if tie.any():
                    raise ValueError("ambiguous frame")
                c.append(val)
            next_delay[side] = [c[1],c[2],old[1],s[b+5]]
            new[b] = (c[0]-1) % 3
            new[b+1] = (s[b]+old[0]) % 3
            new[b+2] = (s[b+1]+old[2]) % 3
            for i in range(b+3,b+7):
                new[i] = target(i,s,left,right)
        a = np.zeros_like(s[0])
        x = (a,self.delay[0,3],s[6])
        y = (a,self.delay[1,3],s[13])
        for k in range(3):
            new[k+14] = contact(x[k],y[k],x[k-1],y[k-1])
        self.s, self.delay = new,next_delay
        return output(new).copy()
