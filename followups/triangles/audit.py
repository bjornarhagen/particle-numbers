"""Independent geometry, resource reduction and sharp boundary checks. Stdout only."""
import cmath
from collections import Counter
from itertools import product
from math import tau
import random

def edges(z):
    return zip(z,z[1:]+z[:1])


def centered(u,m):
    x = u%m
    if 2*x == m:
        raise ValueError("antipodal")
    return x-m if 2*x>m else x


def geometric(z,m):
    # A triangle turns once positively exactly when each short step is positive.
    s = [centered(v-u,m) for u,v in edges(z)]
    return int(min(s)>0)-int(max(s)<0)


def parity(z,m):
    # Baseline. Single binary toggle, independent of orientation.
    state = True
    for a,b in edges(z):
        if 2*abs((a%m)-(b%m))>m:
            state = not state
    return state


def angular(z):
    return cmath.phase(z)/tau


def unit(f):
    return cmath.exp(1j*tau*f)


def reference(z,early=False):
    # Independent stationary complex calculation from oriented angular
    # increments instead of integer cut codes. Steps are all in turns.
    if early:
        z = [u*unit(-k/3) for k,u in enumerate(z)]
    a = 1+0j if early else unit(-1/3)
    for u,v in edges(z):
        p = angular(v*u.conjugate())
        assert .5-abs(p)>1e-11
        a *= unit(p/3)
    return (1+0j,a,a*a)


def detect(a,b):
    out = []
    for k in range(3):
        p = angular(a[k]*a[k-1].conjugate())
        q = angular(b[k]*b[k-1].conjugate())
        if 3*abs(p*angular(b[k])-q*angular(a[k])) >= .5:
            out.append(-1+0j)
            continue
        carrier,step = (a,p) if abs(p)>=abs(q) else (b,q)
        out.append(carrier[k].conjugate() if step<0 else carrier[k])
    return out


def distance(w,y):
    return max(abs(z-unit(i*y/3)) for i,z in enumerate(w))


def grid():
    wires = [[0,i,j] for i,j in product(range(15),repeat=2)]
    wires = [x for x in wires if geometric(x,15)>=0]
    totals = Counter()
    records = []
    for x in wires:
        bit = geometric(x,15)
        count = sum(centered(b-a,15)<=-3 for a,b in edges(x))
        early_degree = geometric([v-5*j for j,v in enumerate(x)],15)
        assert early_degree == bit-1+count
        totals[bit,count] += 1
        assert parity(x,15) == (not bit)
        z = [unit(u/15) for u in x]
        records.append((bit,reference(z,True),reference(z)))
    ok = eq = 0
    worst = 0.
    for (x,e,a),(y,f,b) in product(records,repeat=2):
        truth = 1-x*y
        ok += distance(detect(e,f),truth)<1e-11
        delta = distance(detect(a,b),truth)
        worst = max(worst,delta)
        eq += delta<1e-11
    print("counts by (bit, steps below -1/6)",sorted(totals.items()))
    print("independent early",ok,"late",eq,"max canonical error %.3g"%worst)
    assert ok==13993 and eq==38809 and worst<1e-11


def arbitrary():
    rng = random.Random(97105)
    m = 1000003
    gap = 0.
    n = 0
    def example():
        while True:
            x = [rng.randrange(m) for _ in range(3)]
            bit = geometric(x,m)
            if bit>=0:
                break
        assert parity(x,m)==(not bit)
        offset = rng.random()
        arrows = [unit(u/m+offset)*10**rng.uniform(-5,5) for u in x]
        return bit,reference(arrows)
    for _ in range(10000):
        x,a = example()
        y,b = example()
        gap = max(gap,distance(detect(a,b),1-x*y))
        n += 1
    print("independent irregular rotated and scaled pairs",n,"max error %.3g"%gap)
    assert gap<1e-11


def boundaries():
    def selected(z,m):
        try:
            return geometric(z,m)
        except ValueError:
            return "tie"
    # First edge -1/6 before early bias on 18ths.
    early = [selected([0,x-6,-12],18) for x in (-2,-3,-4)]
    # Move the ends of one 1/3 edge in opposite directions on 120ths.
    late = [selected([-e,40+e,80],120) for e in (9,10,11)]
    print("early alias, adjusted degree",early,"canonical angular corruption",late)
    assert early==[-1,"tie",0] and late==[1,"tie",0]
    # Check exact binary signed-cut parity on a second complete grid.
    counts = Counter()
    for x in product(range(27),repeat=3):
        bit = geometric(list(x),27)
        if bit < 0:
            continue
        assert parity(list(x),27)==(bit==0)
        counts[bit]+=1
    print("one-bit prefix, 27-direction grid",sorted(counts.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    grid()
    arbitrary()
    boundaries()
