"""211. Solve the low degrees in the Cayley coordinate, then test the lifting obstruction."""
import csv
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
PRIMES = (5,7,11,13,17,19)
ODD = range(3,24,2)
N = 24
WIDTH = 32
MASK = (1<<WIDTH)-1


def save(name,cols,rows):
    with (HERE/(name+".csv")).open("w",newline="") as out:
        w = csv.writer(out,lineterminator="\n")
        w.writerow(cols.split())
        w.writerows(rows)


@cache
def basis(d):
    """[degree d] Y(x) Y(y) Y(r), evaluated at x=1 and symbolic y."""
    co = defaultdict(lambda:[0]*(d+1))
    for i in range(d+1):
        for j in range(d-i+1):
            for s in range((d-i-j)//2+1):
                k = d-i-j-2*s
                if not k and s:
                    continue
                # r^k = (−1)^k (x+y)^k (1+xy)^−k
                v = co[tuple(sorted((i,j,k)))]
                factor = (-1)**(k+s)*(comb(k+s-1,s) if k else 1)
                for t in range(k+1):
                    v[j+s+t] += factor*comb(k,t)
    return co


@cache
def form(p,d):
    # Pack coefficient vectors for fast evaluation. Inputs and reduced
    # coefficients lie in [0,18], at most 24^3 triples. No carry is possible.
    assert N**3*(p-1)**4 < 1<<WIDTH
    return [(i,j,k,sum((a%p)<<(t*WIDTH) for t,a in enumerate(v)))
            for (i,j,k),v in basis(d).items() if any(a%p for a in v)]


def evaluate(p,d,a):
    packed = sum(t*a[i]*a[j]*a[k] for i,j,k,t in form(p,d) if a[i] and a[j] and a[k])
    return tuple(((packed>>(i*WIDTH))&MASK)%p for i in range(d+1))


@cache
def power(e):
    if not e:
        return (1,)+(0,)*(N-1)
    if e<0:
        return tuple(x*(-1)**j for j,x in enumerate(power(-e)))
    # Multiply by (1+x)/(1−x).
    a = power(e-1)
    out = [1]
    for i in range(1,N):
        out.append(a[i]+a[i-1]+out[-1])
    return tuple(out)


def example(p,s=1,l=1,b=0):
    return tuple(sum(t)*l%p for t in zip(*(power(s*i+b) for i in (-2,-1,3))))


def shift(p,a,b):
    z = power(b)
    return tuple(sum(a[j]*z[i-j] for j in range(i+1))%p for i in range(N))


def normalize(p,a):
    for i in (1,p):
        a = shift(p,a,i*(-a[i]*pow(2*a[0],-1,p)%p))
        assert a[i]==0
    return a


def expected(p):
    return {normalize(p,example(p,s,l)) for s in (-1,1) for l in range(1,p)
            if (s*l**3-1)%p==0}


@cache
def target(p,d):
    return evaluate(p,d,example(p))


def obstruction(p,d,a):
    return tuple((r-s)%p for r,s in zip(target(p,d),evaluate(p,d,a)))


@cache
def pivots(p,m,d):
    # Each column can be evaluated at the shortest possible prefix.
    a = [0]*N
    a[0] = m
    if m:
        a[3] = 216*pow(m*m,-1,p)%p
        ids = (d-3,d) if d!=p else (d-3,)
    else:
        a[1] = 1
        ids = (d-2,)
    ref = evaluate(p,d,a)
    cols = []
    for i in ids:
        a[i] = 1
        cols.append(tuple((x-y)%p for x,y in zip(evaluate(p,d,a),ref)))
        a[i] = 0
    if len(ids)==1:
        i = next((i for i,b in enumerate(cols[0]) if b),None)
        if i is None:
            return ids,cols,None
        return ids,cols,(i,pow(cols[0][i],-1,p))
    a,b = cols
    for i in range(d+1):
        for j in range(i+1,d+1):
            det = (a[i]*b[j]-a[j]*b[i])%p
            if det:
                return ids,cols,(i,j,pow(det,-1,p))
    return ids,cols,None


def solve(p,cols,pivot,r):
    if len(cols)==1:
        if not pivot:
            if not any(r):
                yield from ((x,) for x in range(p))
            return
        i,inv = pivot
        x = r[i]*inv%p
        if all(x*b%p==z for b,z in zip(cols[0],r)):
            yield x,
        return
    a,b = cols
    if pivot:
        i,j,inv = pivot
        x = (r[i]*b[j]-r[j]*b[i])*inv%p
        y = (r[j]*a[i]-r[i]*a[j])*inv%p
        if all((x*u+y*v)%p==z for u,v,z in zip(a,b,r)):
            yield x,y
        return
    # Rank at most one.
    i = next((i for i,k in enumerate(b) if k),None)
    for x in range(p):
        options = range(p) if i is None else ((r[i]-x*a[i])*pow(b[i],-1,p)%p,)
        for y in options:
            if all((x*u+y*v)%p==z for u,v,z in zip(a,b,r)):
                yield x,y


def start(p,m):
    if m:
        yield (m,0,0,216*pow(m*m,-1,p)%p)+(0,)*(N-4)
    else:
        for j in range(1,p):
            if j**3%p==648%p:
                yield (0,j)+(0,)*(N-2)


def extend(p,d,a):
    m = a[0]
    ids,cols,pivot = pivots(p,m,d)
    choices = range(p) if not m and d>=9 and d-5!=p+1 else (None,)
    for v in choices:
        prefix = list(a)
        if v is not None:
            prefix[d-5] = v
        r = obstruction(p,d,prefix)
        if not m:
            r = tuple(t*pow(a[1]**2,-1,p)%p for t in r)
        for sol in solve(p,cols,pivot,r):
            for i,w in zip(ids,sol):
                prefix[i] = w
            yield tuple(prefix)


def prefixes(p):
    live = [a for m in range(p) for a in start(p,m)]
    for d in ODD:
        if d>3:
            previous = live
            live = []
            for a in previous:
                live.extend(extend(p,d,a))
                if len(live)>100000:
                    raise RuntimeError(f"unresolved at {p=}, {d=}")
        yield d,live


def lift():
    # In x,r coordinates w=(zv)^−1. Compute B_A directly,
    # then divide its odd part by its even part.
    a = (-2,-1,3)
    B = {(i,j):sum(power(u-v)[i]*power(w-v)[j]
                   for u in a for v in a for w in a)
         for i in range(4) for j in range(11)}
    assert B[0,0]==27
    T = {}
    for (i,j),b in B.items():
        c = b if (i+j)%2 else 0
        for s in range(i+1):
            for t in range(j+1):
                if (s+t)%2==0 and s+t>0:
                    c -= B[s,t]*T[i-s,j-t]
        T[i,j] = Q(c,27)
    assert not any(T[0,j] for j in range(11))
    R = []
    for j in range(11):
        val = -24*T[1,j]
        for k in range(j+1):
            val += T[1,k]*(T[3,j-k]-12*T[1,j-k])-T[2,k]*T[2,j-k]
        R.append(val)
        yield "coefficient",j,T[1,j],T[2,j],T[3,j],val
    for p in (3,)+PRIMES:
        if 2*B[0,0]%p==0:
            yield "order",p,"","","","undefined"
            continue
        assert all(q.denominator%p for q in (*T.values(),*R))
        yield "order",p,"","","",next((i for i,x in enumerate(R) if x.numerator%p),"-")


def branches():
    for p in PRIMES:
        target_sets = expected(p)
        results = []
        for d,live in prefixes(p):
            projected = [tuple(x if i==0 or i<=d-3 or (i%2 and i<=d) else 0
                               for i,x in enumerate(row)) for row in target_sets]
            for m in range(p):
                got = {a for a in live if a[0]==m}
                want = {a for a in projected if a[0]==m}
                extra = got-want
                missing = want-got
                assert not missing
                cols = [""]*3
                if d==23:
                    x = {a[:21] for a in got}
                    y = {a[:21] for a in want}
                    # Exploratory after preview. First differing order,
                    # even when the forecast of full agreement failed.
                    assert len(y)<=1
                    first = ""
                    if x-y:
                        b = next(iter(y),())
                        first = min(i for a in x-y for i in range(21)
                                    if not b or a[i]!=b[i])
                    cols = [len(x-y),len(y-x),first]
                results.append((p,m,d,len(got),len(want),len(extra),len(missing),*cols))
        for m in range(p):
            rows = [row for row in results if row[1]==m]
            first = next((r[2] for r in rows if r[5]==r[6]==0),None)
            persists = first is not None and all(r[5]==r[6]==0 for r in rows if r[2]>=first)
            for r in rows:
                yield (*r,first,int(persists))


def proportional(p,d,n):
    # P_{d+3} = k V P_d. First mixed coefficient gives k.
    k = (d+3)*pow(2,-1,p)%p

    def poly(j):
        return [int(i in (0,j))+(-1)**j*comb(j,i) for i in range(j+1)]

    a = [0,0]+poly(d)+[0,0]
    b = poly(d+3)
    diff = [(z+k*(a[i]+a[i+1]))%p for i,z in enumerate(b)]
    if d+3==n:
        diff = diff[1:-1]
    return int(k!=0 and not any(diff))


def controls():
    for p in PRIMES:
        for n,ds in [(p*p,range(4,p*p-2,2)),(p**3,(p*p-1,))]:
            for d in ds:
                yield "order",p,n,d,proportional(p,d,n),""
        for row in sorted(expected(p)):
            for b in (1,p):
                translated = shift(p,row,b)
                ok = all(not any(obstruction(p,d,translated)) for d in ODD)
                yield "shift",p,row[0],b,int(ok),int(normalize(p,translated)==row)
            a = list(row)
            a[2] = (a[2]+1)%p
            fail = next((d for d in ODD if any(obstruction(p,d,a))),"-")
            yield "change",p,row[0],2,fail,""


if __name__=="__main__":
    save("branches","p m D live predicted extra missing extra20 missing20 exploratory_order first persists",branches())
    save("lift","kind index alpha beta gamma R",lift())
    save("controls","kind p index parameter result normalized",controls())
