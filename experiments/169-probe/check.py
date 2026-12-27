"""Check study 169 from bit intersections, moments and rational intervals."""
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


def read(name,header):
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==header.split()
        yield from data


def check(data,*expected):
    row = next(data)
    assert row==list(map(str,expected)),(row,expected)


# Half a slot and the polynomial coefficients on units of 1/128^5.
pulses = [10*128**2*t**3-15*128*t**4+6*t**5 for t in range(1,128,2)]
a,b,c = (F(sum(z**j for z in pulses),64*128**(5*j)) for j in (1,2,3))
mu = F(1,9)
gain2 = F(121,25)/(F(2,9)*b-mu*mu)
D = F(3997,4000*40)
B = 4000*D**2/(1600*4003)
H = B*D
scale = 6*H*gain2*c


def root(z):
    power = 1<<100
    s = isqrt(int(power**2*z))
    assert F(s*s,power*power)<=z<F((s+1)**2,power*power)
    return F(s,power),F(s+1,power)


def spacing(n):
    g,l = root(gain2)
    q,r = root(5)
    return g*(q-1)*scale/(2*n),l*(r-1)*scale/(2*n)


def nearest(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


def settings():
    out = read("settings","name value")
    assert a==F(1,2) and 0<gain2<81 and B*1600<1 and b>2*mu*a
    assert F(13)<root(185)[0]<root(185)[1]<14
    # |c|<3/16, |d|<3/32 and 0<e<2/5 for the alternative filter.
    assert 9*(3+F(3,16)+F(3,32)+F(2,5))<40
    lo,hi = spacing(69)
    bound = nearest(lo*10**12)
    assert bound==nearest(hi*10**12)
    assert F(1,10**8)<lo<hi<F(1,10**7)

    for z,y in ((-101,1),(-99,2),(99,2),(101,3)):
        assert {nearest((2*x+d*z/200)/u)
                for x,d,u in product((lo,hi),repeat=3)}=={y}
    for name,z in (("A1",a),("A2",b),("A3",c),("mu",mu),("G2",gain2),
                   ("D",D),("B",B),("H",H),("nK_over_G",scale),
                   ("golden_unit69_x1e12",bound)):
        check(out,name,z)
    assert next(out,None) is None


def by_gaps(gaps):
    return {sum(gaps[:j]) for j in range(len(gaps))}


def polarities():
    table = []
    for x,y,z in product((0,1),repeat=3):
        axy = axz = ayz = axyz = 0
        for j,k in product((-1,1),repeat=2):
            u,v = x+j*y+k*z,mu*(1+j+k)
            P = b*u*u-2*a*u*v+v*v
            Q = c*u**3-3*b*u*u*v+3*a*u*v*v-v**3
            axy += j*P
            axz += k*P
            ayz += j*k*P
            axyz += j*k*Q
        table.append((axy/8,axz/8,ayz/8,axyz/24))
    return list(zip(*table,strict=True))


def signals(n,points):
    x = sum(1<<i for i in points)
    m = x.bit_count()
    rotations = [((x|(x<<n))>>i)&((1<<n)-1) for i in range(n)]
    pairs = [(x&y).bit_count() for y in rotations]
    triples = []
    W = polarities()
    # Reconstruct v moments independently from occupied subsets of
    # three taps. Verify extraction via one sum with a weight for
    # each number of occupied taps, allowing all eight local words.
    for i,j in product(range(n),repeat=2):
        t = (x&rotations[i]&rotations[j]).bit_count()
        p,q,r = pairs[i],pairs[j],pairs[j-i]
        counts = (n-3*m+p+q+r-t,m-q-r+t,m-p-r+t,r-t,
                  m-p-q+t,q-t,p-t,t)
        assert min(counts)>=0 and sum(counts)==n
        def dot(weights):
            return sum(x*y for x,y in zip(counts,weights,strict=True))
        for h,z in enumerate((p,q,r)):
            assert dot(W[h])==b*z-2*mu*a*m+n*mu**2
        assert dot(W[3])==c*t-mu*b*(p+q+r)+3*mu*mu*a*m-n*mu**3
        triples.append(t)
    avg = F(m,n)
    R = 1-B*gain2*((b-2*mu*a)*avg+mu**2)
    I = 2*D*F(4000,4003)*(avg*a-mu)
    I -= H*gain2*((c-3*mu*b+3*mu**2*a)*avg-mu**3)
    return R,I,pairs,triples


def readout():
    rows = read("readout","n marks offsets launches single_R single_I_over_G different p q X Y")
    for n,x,y in (
            (12,{0,1,3,4,5,8},{0,3,4,5,7,8}),
            (17,by_gaps([3,1,2,2,4,1,4]),by_gaps([3,1,4,1,2,2,4])),
            (27,by_gaps([7,1,8,1,2,8]),by_gaps([1,8,7,1,2,8])),
            (24,{0,1,2,3,4,5,6,8,10,11,19,21},{0,1,2,3,4,6,7,8,9,11,17,22})):
        R,I,p,t = signals(n,x)
        r,j,q,u = signals(n,y)
        assert R==r and I==j and p==q
        diff = [(*divmod(i,n),z,u[i]) for i,z in enumerate(t) if z!=u[i]]
        assert bool(diff)==(n in (17,27))
        check(rows,n,len(x),n*n,4*n*n+1,R,I,len(diff),*(diff[0] if diff else [""]*4))
    assert next(rows,None) is None


def family():
    cases = {}
    for folder in ("139-contact","148-mixed"):
        with (HERE.parent/folder/"trials.csv").open() as stream:
            for row in csv.DictReader(stream):
                assert int(row["ticks"])>=2100 and int(row["last_tick"])<=2100
                assert int(row["unresolved"])==0
                assert int(row["positive"])-int(row["negative"])==int(row["winding"])
                key = (folder[:3],row["case"])
                assert key not in cases
                cases[key] = int(row["winding"])
    with (HERE.parent/"139-contact"/"sectors.csv").open() as stream:
        events = list(csv.DictReader(stream))
    for n in range(15,19):
        selected = [r for r in events if int(r["gap"])==n and int(r["tick"])<=2100]
        assert all(int(r["reference"])==30-n for r in selected)
        assert sum(int(r["positive"]) for r in selected)==(44 if n<18 else 43)
        assert sum(int(r["negative"]) for r in selected)==(43 if n<18 else 42)
        cases["139-transfer",f"g{n}"] = 1
    for n in range(11,19):
        for rev in (False,True):
            tag = ("r" if rev else "g")+str(n)
            pts = {0,2,6}
            if rev:
                pts |= {n,n+4,n+6}
            study = "148" if rev else "139" if n<=14 else "139-transfer"
            yield study,tag,n*(1+rev),pts,cases.pop((study,tag))
    for tag,offsets in (("A",(2,2,2,4,4)),("B",(4,4,2,2,2))):
        pts = {j+i for j,k in zip((0,13,27,41,55),offsets,strict=True)
               for i in (0,k,6)}
        yield "148",tag,69,pts,cases.pop(("148",tag))
    for tag,pts in (("A",{0,2,6,12,14,18,26,28,32}),("B",{0,2,6,12,14,18,25,27,31})):
        yield "139",tag,39,pts,cases.pop(("139",tag))
    assert not cases
    yield "control","outside",27,{0,4,9},""


def odd(n,x,d,top,low):
    # Direct cubic of a filtered mask, using binomial coefficients.
    r = s = 0
    p,q = top+[-x for x in top[::-1]],low+[-x for x in low[::-1]]
    for i in range(n):
        u = sum(v for j,v in enumerate(p) if (i+j)%n in x)
        v = sum(v for j,v in enumerate(q) if (i+j)%n in x)
        r -= u**3+3*d*u*v*v
        s -= 3*u*u*v+d*v**3
    return F(r,6),F(s,6)


def turns():
    out = read("turns","source case n marks target c6 c7 c8 c9 e9 six two gold_a gold_b "
               "other_a other_b unit I6 W6 I7 W7 I8 W8")
    correct,extra = Counter(),Counter()
    for study,tag,n,x,w in family():
        def T(i,j):
            return len(x&{(t-i)%n for t in x}&{(t-j)%n for t in x})
        def cubic(weights):
            return sum(sum(v for j,v in weights if (i+j)%n in x)**3 for i in range(n))
        profile = [(0,4),(2,4),(6,2),(8,2),(9,1)]
        two = F(cubic(profile)-cubic([(9-i,v) for i,v in profile]),96)
        c6,c7,c8,c9 = (T(2,j)-T(j-2,j) for j in range(6,10))
        e = T(4,9)-T(5,9)
        six = c6+c8+c9
        gold = odd(n,x,5,[1,1,F(-1,2),0,1],[0,0,F(1,2),0,0])
        other = odd(n,x,185,[1,2,F(11,16),F(-11,32),F(13,16)],
                    [0,0,F(-1,16),F(1,32),F(-3,80)])
        unit,zero = odd(n,x,0,[1,1,1,0,1],[0]*5)
        assert not zero
        step = spacing(n)
        if tag=="outside":
            assert c6==c7==c8==c9==0 and e==1 and gold==(1,0)
            actual = [z*scale/n for z in root(gain2)]
        else:
            assert c7==-e and w==six==two
            assert gold==(F(-w,2),F(w,2))
            assert other==(F(11*w,16),F(-w,16))
            assert unit==w+c7
            actual = [w*z for z in step]
        decimals = []
        for k in (6,7,8):
            digits = {nearest(y*10**k) for y in actual}
            assert len(digits)==1
            digit = digits.pop()
            counts = {nearest(F(digit,10**k)/u) for u in step}
            assert len(counts)==1
            count = counts.pop()
            decimals += [digit,count]
            if tag!="outside":
                score = extra if n==39 else correct
                score[k] += count==w
        check(out,study,tag,n,len(x),w,c6,c7,c8,c9,e,six,two,*gold,*other,unit,*decimals)
    assert next(out,None) is None
    return correct,extra


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    settings()
    readout()
    correct,extra = turns()
    print("169 checked the two-tick response and both kernels, successes out of 18",
          dict(correct),"plus two supplementary rings",dict(extra))
