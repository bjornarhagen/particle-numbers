"""A passive interior between two separately driven product banks. Standard library only."""
from fractions import Fraction
from itertools import product
from random import Random


def impulse(d):
    g = min(abs(d), 480)
    q = Fraction(g,6) + Fraction(g,24)**3
    return (1 if d >= 0 else -1)*int(q+Fraction(1,2))


FORCE = {g:impulse(g) for g in range(-480,481)}


class Motion:
    """External signals on fixed contacts. No output is read by the filters."""

    def __init__(self):
        self.x = []
        self.v = []
        self.edges = []
        self.drives = []
        self.gaps = set()

    def site(self, position):
        i = len(self.x)
        self.x.append(position)
        self.v.append(0)
        return i

    def bank(self, targets, base, delay, sign, left=0, right=1):
        def add(x):
            return self.site(base + (1-sign)//2 + sign*x)
        u, s, v, w = map(add,(1,-1,1,8))
        self.drives.extend([
            (u, delay, left, sign, 0, (10,-34,48,-34,10)),
            (s, delay, left, sign, -1, (0,4,-7,4,0)),
            (v, delay, right, sign, 0, (10,-31,43,-31,10)),
            (w, delay, right, -sign, -1, (10,-31,43,-31,10))])
        for j, receiver in enumerate(targets):
            mixer = add(2*j)
            self.edges.extend((mixer,i) for i in (u,s,(v,w)[j],receiver))

    def step(self, streams, tick, force=FORCE,freeze=None):
        for i,d,port,s,bias,f in self.drives:
            u = bias
            for lag,c in enumerate(f):
                k = tick-d-lag
                if k >= 0:
                    u += c*streams[port][k]
            self.v[i] += s*u
        for i,j in self.edges:
            gap = self.x[i]-self.x[j]
            self.gaps.add(abs(gap))
            k = force[max(-480,min(gap,480))]
            if freeze==(i,j):
                k = -14
            self.v[i] -= k
            self.v[j] += k
        for i,speed in enumerate(self.v):
            self.x[i] += speed


def gate():
    m = Motion()
    outputs = [m.site(0),m.site(0)]
    for d,s in ((0,1),(1,-1),(1,-1),(2,1)):
        m.bank(outputs,0,d,s)
    return m


def expected(streams,tick):
    if tick < 0:
        return (0,0)
    a,b = (s[tick] for s in streams)
    return a*b,a*(1-b)


def guide(length, h=45, anchor=29):
    assert length>0
    m=Motion()
    rails = [(m.site(j*h),m.site(j*h)) for j in range(length+1)]
    for p,q in zip(rails,rails[1:]):
        m.edges.extend(zip(p,q))
    for j,sign in ((0,1),(length,-1)):
        for delta in (0,1):
            m.bank(rails[j],j*h,j+delta+int(sign<0),sign*(1-2*delta))
        for _ in range(2):
            i=m.site(j*h-sign*anchor+int(sign<0))
            m.edges.extend((i,u) for u in rails[j])
            m.drives.append((i,0,0,-sign,14,()))
    return m


def run(length, streams, fault=None):
    h=44 if fault=="slope" else 45
    m=guide(length,h)
    initial=m.x[:]
    if fault=="cut":
        m.edges.remove((0,2))
    if fault=="bias":
        m.drives[-1]=(m.drives[-1][0],0,0,1,13,())
    if fault in ("far","early"):
        delta=1 if fault=="far" else -1
        m.drives=[(i,d+delta*int(d>=length and bool(f)),p,s,b,f)
                  for i,d,p,s,b,f in m.drives]
    rule=FORCE
    if fault=="simple":
        rule={d:(d+2)//5 for d in FORCE}
    assert not set(i for i,*_ in m.drives).intersection(range(2*(length+1)))
    peak=0
    for t in range(len(streams[0])):
        m.step(streams,t,rule, (6,8) if fault=="frozen" else None)
        for j in range(length+1):
            observation = tuple(m.x[2*j+k]-h*j for k in (0,1))
            answer = expected(streams,t-2-j)
            if observation!=answer:
                if not fault:
                    raise AssertionError((t,j,observation,answer))
                return t+1,j,observation,answer
        peak=max(peak,max(map(abs,m.v)))
    assert not fault and m.x==initial and not any(m.v)
    assert len(m.edges)==2*length+40 and len(m.x)==2*length+30
    return len(m.x),len(m.edges),len(m.drives),max(m.gaps),peak


def main():
    rng=Random(9201)
    tests=list(product(product((0,1),repeat=2),repeat=4))
    seq=[a for word in tests for a in word]+[(rng.randrange(2),rng.randrange(2)) for _ in range(1000)]
    for length in [1,2,3,8,31,96]:
        streams=tuple(zip(*(seq+[(0,0)]*(length+10))))
        print("length",length,"slots",len(seq),"sites edges drives gap speed",run(length,streams))
    streams=tuple(zip(*([(1,1),(0,1),(1,0),(0,0)]+[(0,0)]*30)))
    for f in ["slope","cut","bias","simple","far","early","frozen"]:
        print(f,"first mismatch (tick, site, pair, expected)",run(8,streams,f))


if __name__=="__main__":
    main()
