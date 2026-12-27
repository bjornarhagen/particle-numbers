"""Study 169. Apply signed copies of the velocity at specified offsets."""
from collections import Counter
import csv
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import floor, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
STEP = F(1,40)
GAMMA = F(3,50)
g = STEP*GAMMA/2
D = STEP*(1-g)
B = STEP**2*D**2/(1+g)
H = B*D


def save(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def pulse(j):
    t = F(min(2*j+1,255-2*j),128)
    return t**3*(10+t*(6*t-15))


P = [pulse(j) for j in range(128)]
A1,A2,A3 = [sum(t**k for t in P)/128 for k in (1,2,3)]
MU = 2*A1/9
G2 = F(11,5)**2 / (2*A2/9-MU**2)
SCALE = 6*H*G2*A3


@dataclass(frozen=True)
class Quad:
    """a+b*sqrt(r), for r=5 or 185."""
    a: F
    b: F
    r: int

    def lift(self,v):
        if isinstance(v,Quad):
            assert self.r==v.r
            return v
        return Quad(F(v),F(0),self.r)

    def __add__(self,v):
        w = self.lift(v)
        return Quad(self.a+w.a,self.b+w.b,self.r)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a,-self.b,self.r)

    def __sub__(self,v):
        return self+(-v)

    def __rsub__(self,v):
        return -self+v

    def __mul__(self,v):
        w = self.lift(v)
        return Quad(self.a*w.a+self.r*self.b*w.b,
                    self.a*w.b+self.b*w.a,self.r)

    __rmul__ = __mul__

    def __truediv__(self,v):
        return self*F(1,v)

    def sign(self):
        if not self.b:
            return (self.a>0)-(self.a<0)
        if not self.a or (self.a>0)==(self.b>0):
            return 1 if self.b>0 else -1
        return 1 if (self.a**2>self.r*self.b**2)==(self.a>0) else -1


GOLD = Quad(F(-1,2),F(1,2),5)
ALT = Quad(F(11,16),F(-1,16),185)


def physical_compare(z,y):
    """Exact sign of G*z-y by comparison of squares."""
    s = z.sign()
    if s==0:
        return (y<0)-(y>0)
    if y*s<=0:
        return s
    return s*(G2*z*z-y*y).sign()


def approximate(z):
    return sqrt(float(G2))*(float(z.a)+float(z.b)*sqrt(z.r))


def nearest(z):
    # The approximate integer is accepted only by the exact test.
    y = floor(approximate(z)+.5)
    assert physical_compare(z,F(2*y-1,2))>=0
    assert physical_compare(z,F(2*y+1,2))<0
    return y


def decode(y,unit):
    w = floor(float(y)/approximate(unit)+.5)
    assert physical_compare(unit*F(2*w-1,2),y)<=0
    assert physical_compare(unit*F(2*w+1,2),y)>0
    return w


def settings():
    assert min(P)>0 and max(P)<1 and A2>2*MU*A1
    assert G2<81 and B*40**2<1
    unit = GOLD*SCALE/69
    assert physical_compare(unit,F(1,10**8))>0
    for offset in (-101,-99,99,101):
        # I=2 G*unit displaced by offset percent of half a spacing.
        y = F(2)+F(offset,200)
        assert floor(y+F(1,2))==2+(offset>100)-(offset< -100)
    yield from zip("A1 A2 A3 mu G2 D B H nK_over_G golden_unit69_x1e12".split(),
                   (A1,A2,A3,MU,G2,D,B,H,SCALE,nearest(10**12*unit)),strict=True)


@lru_cache(maxsize=None)
def slot(weight,total):
    # Scale the imaginary coordinate by dividing by G. Keep G² in |u|².
    # Folding neighbors at the ends of each slot leaves the full spatial
    # sum unchanged. Exchanged neighbor values appear exactly once each.
    v = [weight*t-MU*total for t in P]
    older = [-STEP*(1+g)*z for z in v]
    u1 = [-(1-g)*z/(1+g) for z in older]
    assert u1==[D*z for z in v]
    losses = [G2*z*z for z in u1]
    R = [1-STEP**2*w/(1+g) for w in losses]
    lap = [256*(u1[j-1]+u1[(j+1)%128]-2*z) for j,z in enumerate(u1)]
    I0 = [(2*z+STEP**2*l)/(1+g) for z,l in zip(u1,lap,strict=True)]
    I = [y-STEP**2*w*z/(1+g) for y,w,z in zip(I0,losses,u1,strict=True)]
    assert sum(I0)==2*sum(u1)/(1+g)
    return sum(R)/128,sum(I)/128,sum(v)/128,sum(I0)/128


def measure(x,taps):
    total = sum(a for j,a in taps)
    hist = Counter(sum(a*x[(i+j)%len(x)] for j,a in taps) for i in range(len(x)))
    r = y = mean = linear = F(0)
    for w,n in hist.items():
        center = w-MU*total
        # 0<=pulse<=1, bound the absolute velocity by endpoint tests.
        for val in (center,-MU*total):
            e = 1600-G2*val*val
            assert (e.sign()>0 if isinstance(e,Quad) else e>0)
        a,b,c,d = slot(w,total)
        r += n*a
        y += n*b
        mean += n*c
        linear += n*d
    return r/len(x),y/len(x),mean/len(x),linear/len(x)


def ring(n,marks):
    return tuple(int(i in marks) for i in range(n))


def single(x):
    r,y,_,_ = measure(x,[(0,1)])
    m = len(x)*((1-r)/(B*G2)-MU**2)/(A2-2*MU*A1)
    assert m==sum(x)
    return r,y,m


def recover(x,m,p,q):
    n = len(x)
    xy = xz = yz = xyz = linear = F(0)
    for b,c in product((-1,1),repeat=2):
        r,y,_,lin = measure(x,[(0,1),(p,b),(q,c)])
        xy += b*r
        xz += c*r
        yz += b*c*r
        xyz += b*c*y
        linear += b*c*lin
    assert not linear
    pairs = tuple((2*MU*A1*m-n*MU**2-n*z/(8*B*G2))/A2 for z in (xy,xz,yz))
    t = (-n*xyz/(24*H*G2)+MU*A2*sum(pairs)-3*MU**2*A1*m+n*MU**3)/A3
    for count,j in zip(pairs,(p,q,q-p),strict=True):
        assert count==sum(u*x[(i+j)%n] for i,u in enumerate(x))
    assert t==sum(u*x[(i+p)%n]*x[(i+q)%n] for i,u in enumerate(x))
    return pairs,t


def readout():
    for n,x,y in (
            (12,(0,1,3,4,5,8),(0,3,4,5,7,8)),
            (17,(0,3,4,6,8,12,13),(0,3,4,8,9,11,13)),
            (27,(0,7,8,16,17,19),(0,1,9,16,17,19)),
            (24,(0,1,2,3,4,5,6,8,10,11,19,21),(0,1,2,3,4,6,7,8,9,11,17,22))):
        x,y = ring(n,x),ring(n,y)
        r,I,m = single(x)
        assert single(y)==(r,I,m)
        contrasts = []
        for p,q in product(range(n),repeat=2):
            ca,ta = recover(x,m,p,q)
            cb,tb = recover(y,m,p,q)
            assert ca==cb
            if ta!=tb:
                contrasts.append((p,q,ta,tb))
        first = contrasts[0] if contrasts else ("",)*4
        yield n,m,n*n,4*n*n+1,r,I,len(contrasts),*first


def family():
    archive = {}
    for number,folder in ((139,"139-contact"),(148,"148-mixed")):
        path = HERE/f"trials{number}.csv"
        if not path.exists():
            path = HERE.parent/folder/"trials.csv"
        with path.open() as stream:
            for r in csv.DictReader(stream):
                tag = (number,r["case"])
                assert not int(r["unresolved"]) and int(r["last_tick"])<=2100<=int(r["ticks"])
                assert tag not in archive
                archive[tag] = int(r["winding"])
    # Only g11..14 have direct 139 trials. Its transfer argument covers
    # g15..18 through tick 2100. Keep those targets labeled separately.
    path = HERE/"sectors139.csv"
    if not path.exists():
        path = HERE.parent/"139-contact"/"sectors.csv"
    targets = Counter()
    with path.open() as stream:
        for r in csv.DictReader(stream):
            if int(r["tick"])<=2100:
                targets[int(r["gap"])] += int(r["positive"])-int(r["negative"])
    for l in range(11,19):
        tag = f"g{l}"
        if l<=14:
            assert targets[l]==archive.pop((139,tag))
        yield "139" if l<=14 else "139-transfer",tag,ring(l,[0,2,6]),targets[l]
        tag = f"r{l}"
        yield "148",tag,ring(2*l,[0,2,6,l,l+4,l+6]),archive.pop((148,tag))
    for tag,signs in (("A","+++--"),("B","--+++")):
        marks = [i+j for i,a in zip((0,13,27,41,55),signs,strict=True)
                 for j in (0,2 if a=="+" else 4,6)]
        yield "148",tag,ring(69,marks),archive.pop((148,tag))
    for tag,starts in (("A",(0,12,26)),("B",(0,12,25))):
        marks = [i+j for i in starts for j in (0,2,6)]
        yield "139",tag,ring(39,marks),archive.pop((139,tag))
    assert not archive
    yield "control","outside",ring(27,[0,4,9]),""


def contrast(x,taps):
    end = taps[-1][0]
    r,y,m,l = measure(x,taps)
    R,Y,M,L = measure(x,[(end-j,a) for j,a in taps])
    assert (r,m,l)==(R,M,L)
    return (Y-y)*len(x)/SCALE


def odd(x,b,c,d,e):
    a = [1,b,c,d,e]
    weights = a+[-z for z in a[::-1]]
    taps = list(enumerate(weights))
    r,y,m,l = measure(x,taps)
    R,Y,M,L = measure(x,[(j,-a) for j,a in taps])
    assert (R,Y,M,L)==(r,-y,-m,-l)
    assert m==l==0*c
    return y*len(x)/SCALE


def unpack(z):
    return z.a,z.b


def turns():
    for source,tag,x,w in family():
        single(x)
        if tag=="A":
            control = single(x)
        if tag=="B":
            assert single(x)==control
        c6,c7,c8,c9 = [contrast(x,[(0,1),(2,1),(j,1)]) for j in range(6,10)]
        e9 = contrast(x,[(0,1),(4,1),(9,1)])
        six = c6+c8+c9
        two = 4*contrast(x,[(0,1),(2,1),(6,F(1,2)),(8,F(1,2)),(9,F(1,4))])
        gold = odd(x,1,GOLD,0,1)
        other = odd(x,2,ALT,-ALT/2,(3*ALT+2)/5)
        wrong = odd(x,1,1,0,1)
        if tag!="outside":
            assert gold==GOLD*w and other==ALT*w
            assert c7==-e9 and six==two==w
        else:
            assert gold==0*GOLD+1 and six==0
        if tag=="g11":
            assert wrong==0
        unit = GOLD*SCALE/len(x)
        decimals = []
        for places in (6,7,8):
            z = nearest(gold*SCALE*10**places/len(x))
            decimals.extend((z,decode(F(z,10**places),unit)))
        yield (source,tag,len(x),sum(x),w,c6,c7,c8,c9,e9,six,two,*unpack(gold),
               *unpack(other),wrong,*decimals)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("settings","name value",settings())
    save("readout","n marks offsets launches single_R single_I_over_G different p q X Y",readout())
    save("turns","source case n marks target c6 c7 c8 c9 e9 six two gold_a gold_b "
         "other_a other_b unit I6 W6 I7 W7 I8 W8",turns())
