"""Recover directed triple counts with a pair of register widths."""
from collections import Counter
import csv
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path


HERE = Path(__file__).resolve().parent
ZERO = (0,0,0)
ONE = (1,0,0)
BETA = (0,1,0)


def save(name,header,data):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)


def add(x,y):
    return x[0]+y[0],x[1]+y[1],x[2]+y[2]


def sub(x,y):
    return x[0]-y[0],x[1]-y[1],x[2]-y[2]


def mul(x,y):
    # Coordinates on 1,beta,beta^2, where beta^3=1-beta^2.
    a,b,c = x
    d,e,f = y
    g = b*f+c*e-c*f
    return a*d+g,a*e+b*d+c*f,a*f+b*e+c*d-g


def scale(k,x):
    return k*x[0],k*x[1],k*x[2]


def ratio(x,y):
    # Exact division where the quotient is a nonnegative integer.
    i = next(i for i,z in enumerate(y) if z)
    q = x[i]//y[i]
    assert q>=0 and scale(q,y)==x
    return q


def reading(bits,r):
    n = len(bits)
    K = 2*n//3
    h = [[ZERO]*n]
    Y = [[ZERO]*(K+1) for _ in range(K+1)]
    for s in range(1,K+1):
        row = [add((bit,0,0),mul(r,h[-1][i-1])) for i,bit in enumerate(bits)]
        h.append(row)
        sq = [mul(x,x) for x in row]
        for t in range(1,s+1):
            a = b = c = 0
            for u,v in zip(sq,h[t],strict=True):
                x,y,z = mul(u,v)
                a += x
                b += y
                c += z
            Y[s][t] = a,b,c
    return Y


def orbit(n,s,t):
    return {((a-c)%n,(b-c)%n) for a,b,c in permutations((0,s,t))}


def recover(n,Y,r):
    K = 2*n//3
    p = [ONE]
    for j in range(2*K):
        p.append(mul(r,p[-1]))
    T = {}
    def place(s,t,value):
        for key in orbit(n,s,t):
            assert T.setdefault(key,value)==value
    def D(s,t):
        return sub(Y[s][t+1],Y[s][t])
    P = [Y[s][s] for s in range(K+1)]
    m = ratio(P[1],ONE)
    place(0,0,m)
    for s in range(1,K):
        L = add(sub(P[s+1],mul(add(ONE,p[3]),P[s])),mul(p[3],P[s-1]))
        for t in range(1,s):
            z = sub(sub(D(s+1,t),D(s,t)),mul(p[3],sub(D(s,t-1),D(s-1,t-1))))
            value = ratio(z,scale(2,p[s+t]))
            place(s,t,value)
            L = sub(L,scale(6*value,p[s+t]))
        pair = ratio(L,scale(3,add(p[s],p[2*s])))
        place(s,0,pair)
        place(s,s,pair)
    # Each hidden class has a pair row on which only its orbit is missing.
    for s in range(1,n):
        gaps = [(s,j) for j in range(n) if (s,j) not in T]
        if gaps and set(gaps)<=orbit(n,*gaps[0]):
            v = m*T[s,0]-sum(T.get((s,j),0) for j in range(n))
            assert v%len(gaps)==0
            place(*gaps[0],v//len(gaps))
    assert len(T)==n*n
    return bytes(T[i,j] for i in range(n) for j in range(n))


def exact(bits):
    n = len(bits)
    m = sum(v<<i for i,v in enumerate(bits))
    views = [((m<<j)|(m>>(n-j)))&((1<<n)-1) for j in range(n)]
    return bytes((m&a&b).bit_count() for a in views for b in views)


def survey(name,n,r,sample):
    weight = BETA if r=="beta" else (Fraction(1,2),0,0) if r=="half" else (int(r),0,0)
    K = 2*n//3
    tables,values,diags = Counter(),Counter(),Counter()
    first = 0
    previous = None
    for bits in sample:
        y = reading(bits,weight)
        recovered = recover(n,y,weight)
        assert recovered==exact(bits)
        tables[recovered] += 1
        key = tuple(tuple(row) for row in y)
        values[key] += 1
        diags[tuple(y[i][i] for i in range(1,K+1))] += 1
        if previous and name!="all":
            first = next((i for i in range(1,K+1) if previous[i]!=key[i]),0)
        previous = key
    assert sorted(tables.values())==sorted(values.values())
    collisions = sum(t*(t-1)//2 for t in tables.values())
    return name,n,r,K,tables.total(),len(tables),len(diags),collisions,first


def necklace(n,k=None):
    numbers = range(1<<n) if k is None else (
        1+sum(1<<j for j in tail) for tail in combinations(range(1,n),k-1))
    for m in numbers:
        if all(m<=(m>>j | (m&((1<<j)-1))<<(n-j)) for j in range(1,n)):
            yield tuple(m>>i&1 for i in range(n))


def by_gaps(gaps):
    return tuple(int(i==0) for g in gaps for i in range(g))


def reversal(n,spread):
    u,v = (3,4) if n==17 else (43,4)
    labels = ("".join("0"*t+"1" for t in (9,10,11,13)) if spread
              else "0"*(u-1)+"1"*(v-1)+"01")
    for w in (labels,labels[::-1]):
        yield by_gaps([3+int(x)-2*int(y) for x,y in zip(w,w[1:]+w[0])])


def studies():
    for n in range(6,14):
        for r in ("1","half","2"):
            yield survey("all",n,r,necklace(n))
    for n in range(6,61):
        p,k = divmod(n,3)
        x = by_gaps((p-1,p+int(k==2),p+1+int(k>0)))
        yield survey("mirror",n,"1",(x,x[::-1]))
    for r in ("beta","1"):
        for n,spread in ((17,False),(137,False),(137,True)):
            yield survey("spread" if spread else "run",n,r,reversal(n,spread))
        for d in (1,2):
            sample = [tuple(int(i%d==0 and i//d in marks) for i in range(12*d))
                      for marks in ((0,1,3,4,5,8),(0,3,4,5,7,8))]
            yield survey("triple",12*d,r,sample)


def integers(bits):
    n = len(bits)
    v = [0]*n
    registers = []
    out = {}
    for s in range(1,2*n//3+1):
        v = [u+x for u,x in zip(v[-1:]+v[:-1],bits,strict=True)]
        registers.append(v)
        square = [x*x for x in v]
        for t,w in enumerate(registers,1):
            out[s,t] = sum(x*y for x,y in zip(square,w,strict=True))
    return out


def nearest(value,den,residue,period):
    return residue+period*((2*(value-residue*den)+period*den)//(2*period*den))


def restore(Q,den):
    # Entries are raw readings multiplied by a common denominator.
    raw = {(0,0):0}
    m = nearest(Q[1,1],den,0,1)
    C = [m]
    for s in range(1,19):
        raw[s,1] = nearest(Q[s,1],den,0,1)
        raw[s,s] = nearest(Q[s,s],den,s*m,6)
        if s==1:
            continue
        d = raw[s,s]-2*raw[s-1,s-1]+raw[s-2,s-2]
        C.append(raw[s,1]-raw[s-1,1]-d//3)
        parity = sum(C[:s])
        for t in range(2,s):
            parity += sum(C[abs(i-t+1)] for i in range(s))
            raw[s,t] = nearest(Q[s,t],den,parity%2,2)
    raw.pop((0,0))
    return raw


def stress():
    for label in ("001101","001011"):
        y = integers(by_gaps([4+int(i) for i in label]))
        den = 100*27*18*18*17
        for sign in (1,-1):
            def perturb(percent):
                return {(s,t):z*den+sign*percent*27*s*s*t for (s,t),z in y.items()}
            q = perturb(99)
            assert restore(q,den)==y
            q[18,17] = perturb(101)[18,17]
            assert restore(q,den)[18,17]==y[18,17]+2*sign
        # 1/6 raw errors aligned with the signs at s=3,t=2.
        plus = ((4,3),(3,1),(2,2))
        minus = ((4,2),(3,3),(2,1))
        perturbed = {key:Fraction(z)+Fraction((key in plus)-(key in minus),6)
                     for key,z in y.items()}
        def decode(data):
            return (sum(data[k] for k in plus)-sum(data[k] for k in minus))*Fraction(1,2)
        assert decode(perturbed)-decode(y)==Fraction(1,2)


def noise():
    stress()
    counts = {k:Counter() for k in (3,4,5)}
    for mask in necklace(27,6):
        y = integers(mask)
        for k,c in counts.items():
            scale = 10**k
            rounded = {(s,t):nearest(z*scale,27*s*s*t,0,1) for (s,t),z in y.items()}
            c[tuple(rounded.values())] += 1
            if k==5:
                q = {(s,t):v*27*s*s*t for (s,t),v in rounded.items()}
                assert restore(q,scale)==y
    for k,c in counts.items():
        yield k,c.total(),len(c),sum(t*(t-1)//2 for t in c.values()),max(c.values())


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("triples","case n r K rings signatures diagonals collisions first",studies())
    save("noise","places rings signatures collisions largest",noise())
