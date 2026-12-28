"""Finite update tests. Inputs and outputs are arrays of actual phase codes."""
import numpy as np
from cells import SIZE, Balanced, Network, run, tick, output, stale, target

RNG = np.random.default_rng(30827)
ZERO = np.array([0,0,0],dtype=np.int16)
ONE = np.array([0,10,20],dtype=np.int16)


def canonical(bits):
    return np.asarray(bits,dtype=np.int16).reshape(-1,1)*ONE


def valid_grid():
    x = np.array([[0,2*i,2*j] for i in range(15) for j in range(15)],np.int16)
    z = np.exp(2j*np.pi*x/30)
    w = np.rint(np.angle(np.roll(z,-1,axis=1)*z.conj()).sum(axis=1)/(2*np.pi)).astype(int)
    return x[w>=0],w[w>=0]


def matches(wire, bits):
    return np.all(wire==canonical(bits),axis=1)


def exhaustive():
    grid,labels = valid_grid()
    n = len(grid)
    x,y = np.repeat(grid,n,axis=0),np.tile(grid,(n,1))
    a,b = np.repeat(labels,n),np.tile(labels,n)
    print("anchored grid",len(grid),"zero,one",np.bincount(labels).tolist())
    older = run(x,y,True)
    mid = run(x,y)
    then = [run(mid,canonical(np.full(len(mid),c))) for c in (0,1)]
    xor = run(run(x,mid),run(y,mid))
    # No prediction is passed into a driving port.
    truth = 1-a*b
    early = int(matches(older,truth).sum())
    late = int(matches(mid,truth).sum())
    cascade = sum(int(matches(then[c],1-truth*c).sum()) for c in (0,1))
    four = int(matches(xor,a^b).sum())
    print("exact triples early late two-stage four-NAND",early,late,cascade,four)
    assert (n,early,late,cascade,four)==(197,13993,38809,77618,38809)
    u = np.array([[0,6,0]],np.int16)
    print("given early failure",run(u,ONE[None],True).tolist(),"late",run(u,ONE[None]).tolist())
    for label in ("slow","unsigned","bypass"):
        count = int(matches(run(x,y,variant=label),truth).sum())
        print(label,"exact",count)
    # These include every pair of discrete reference rotations independently.
    p = (grid[:,None,:]+np.arange(15,dtype=np.int16)[None,:,None]*2) % 30
    for off in range(15):
        wire = p[:,off]
        s = np.zeros((SIZE,n),dtype=np.int16)
        for _ in range(3):
            s = tick(s,wire,wire)
        for side in range(2):
            assert np.array_equal(s[2+7*side],(labels-1)%3)
    print("fixed rotations, checked individual prefixes on both ports",15*n)


def held_cases():
    g,v = valid_grid()
    length = 384
    net = Network([(-1,-2),(-1,0),(-2,0),(1,2)],length,RNG)
    methods = ["reverse","permutation","parallel","forward"]
    events = SIZE*4
    counts = {m:0 for m in methods}
    for frame in range(40):
        a,b = RNG.integers(0,len(g),size=(2,length))
        outer = [g[a],g[b]]
        name = methods[frame%4]
        for _ in range(1 if name=="forward" else 21):
            if name=="permutation":
                net.sweep(RNG.permutation(events),outer)
            elif name=="parallel":
                net.parallel(outer)
            elif name=="forward":
                net.sweep(range(events),outer)
            else:
                net.sweep(reversed(range(events)),outer)
        assert matches(net.arrows(),v[a]^v[b]).all()
        counts[name] += length
    print("live XOR no reset, batches x frames",counts)
    # Start with one corrupted prefix in a zeroed array. The closing
    # edge of a standard one is the only nonzero cut. Also use a rotated
    # one to place the nonzero cut first.
    trials = Network([(-1,-2)],4,RNG)
    base = np.array([[20,0,10],[0,0,0],[20,0,10],[0,10,20]],np.int16)
    outer = [base,np.repeat(ONE[None],4,axis=0)]
    expected = np.array([0,1,0,0])
    trials.state[0][:] = 0
    trials.state[0][0] = 1
    # A stale active trit propagates even though the correct first prefix is flat.
    history = []
    for _ in range(7):
        trials.sweep(reversed(range(SIZE)),outer)
        history.append(trials.arrows()[0].tolist())
    assert matches(trials.arrows(),expected).all()
    assert history[-2:] == [[0,0,10],[0,0,0]]
    print("seven reverse-sweep outputs for a stale state",history)
    # Block the last prefix on one side. Withhold corrections until released.
    block = Network([(-1,-2)],1,RNG)
    block.state[0][2] = 2
    plain = [ONE[None],ONE[None]]
    for _ in range(30):
        block.sweep([i for i in range(SIZE) if i!=2],plain)
    assert matches(block.arrows(),[1]).all()
    for _ in range(7):
        block.sweep(reversed(range(SIZE)),plain)
    assert matches(block.arrows(),[0]).all()
    print("blocked prefix wrong for 30 sweeps, correct after release")
    # A live internal output [0,15,...] can have an antipodal edge.
    ties = np.array([[0,15,0]],np.int16)
    state = stale(1,RNG)
    old = state[0].copy()
    assert np.array_equal(target(0,state,ties,ties),old)
    print("tie hold tested")


def streams():
    # At time t the only +1 cut is on edge t mod 3. Every input has degree one.
    rotation = np.array([[20,0,10],[10,20,0],[0,10,20]],np.int16)
    y = ONE[None]
    s = stale(1,RNG)
    wrong = 0
    for t in range(80):
        s = tick(s,rotation[[t%3]],y)
        if t>=6:
            wrong += int(matches(output(s),[1])[0])
    print("rotating one, unbalanced wrong frames after fill",wrong,"of",74)
    assert wrong == 74
    # Adversarial fair sweeps, each input is a reference shift by +/-1/30.
    s = stale(1,RNG)
    for r in range(60):
        for i in range(SIZE):
            u = (y+(-1 if i==2 else 1))%30
            s[i] = target(i,s,u,y)
        assert matches(output(s),[1]).all()
    print("fair changing gauge wrong 60 of 60 forward sweeps")
    # Matched fixed delays. All comparisons below are on the last output.
    g,v = valid_grid()
    ids = RNG.integers(0,len(g),size=(128,2,96))
    truth = []
    pipe = Balanced(96)
    raw = stale(96,RNG)
    unaligned = 0
    for t,(a,b) in enumerate(ids):
        x = (g[a]+2*RNG.integers(0,15,(96,1))) % 30
        y = (g[b]+2*RNG.integers(0,15,(96,1))) % 30
        z = pipe.push(x,y)
        raw = tick(raw,x,y)
        truth.append(1-v[a]*v[b])
        if t>=6:
            assert matches(z,truth[t-6]).all()
            unaligned += int((~matches(output(raw),truth[t-6])).sum())
    print("consecutive frames, balanced correct",122*96,"unbalanced mismatches",unaligned)
    # All 9 transient carrier pairs per track at sites 1 and 2.
    state = np.zeros((SIZE,81),np.int16)
    state[[5,6,12,13]] = np.indices((3,3,3,3)).reshape(4,-1)
    wires = np.tile(ONE,(81,1))
    site = target(16,state,wires,wires)
    print("determinant rejects at site 2 across 81 transient configurations",int((site==15).sum()))
    assert (site==15).any()

def stream_xor():
    # Three simultaneous layers with explicit alignment of the two input copies.
    g,labels = valid_grid()
    batch = 48
    a,b,c,d = [Balanced(batch) for _ in range(4)]
    echo = np.zeros((7,2,batch,3),np.int16)
    truth = []
    checked = 0
    for t in range(148):
        i,j = RNG.integers(0,len(g),(2,batch))
        x,y = (g[[i,j]] + 2*RNG.integers(0,15,(2,batch,1))) % 30
        # All four registers observe last tick's neighbor outputs.
        shared = output(a.s).copy()
        left,right = output(b.s).copy(),output(c.s).copy()
        original_x,original_y = echo[t%7]
        a.push(x,y)
        b.push(original_x,shared)
        c.push(original_y,shared)
        z = d.push(left,right)
        echo[t%7] = [x,y]
        truth.append(labels[i]^labels[j])
        if t>=20:
            assert matches(z,truth[t-20]).all()
            checked += batch
    print("streaming four-NAND XOR correct after 21 ticks",checked)


def adder():
    # Standard ripple connection, little-endian. Ports 0..3 are A,
    # ports 4..7 are B and port 8 is the incoming carry.
    circuit = []
    def nand(u,v):
        circuit.append((u,v))
        return len(circuit)-1
    carry = -9
    destinations = []
    for j in range(4):
        a,b = -1-j,-5-j
        t = nand(a,b)
        p = nand(nand(a,t),nand(b,t))
        q = nand(p,carry)
        destinations.append(nand(nand(p,q),nand(carry,q)))
        carry = nand(t,q)
    destinations.append(carry)
    depth = []
    for pair in circuit:
        depth.append(1+max(depth[k] if k>=0 else 0 for k in pair))
    print("ripple gates",len(circuit),"depths",[depth[k] for k in destinations])
    net = Network(circuit,512,RNG)
    idx = np.arange(512)
    grid,labels = valid_grid()
    choose = [grid[labels==k] for k in range(2)]
    for trial in range(3):
        if trial:
            idx = RNG.permutation(idx)
        external = []
        for j in range(9):
            bit = (idx>>j)&1
            candidates = np.stack([pool[RNG.integers(len(pool),size=512)] for pool in choose])
            wires = candidates[bit,np.arange(512)]
            external.append((wires+2*RNG.integers(0,15,size=(512,1)))%30)
        for _ in range(7*max(depth)):
            if trial==0:
                net.parallel(external)
            else:
                net.sweep(RNG.permutation(SIZE*len(circuit)),external)
        expect = (idx&15)+((idx>>4)&15)+(idx>>8)
        for j,index in enumerate(destinations):
            assert matches(net.arrows(index),(expect>>j)&1).all()
        print("4-bit + 4-bit + carry, all 512 exact final 5-wire outputs, pass",trial+1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    exhaustive()
    held_cases()
    streams()
    adder()
    stream_xor()
