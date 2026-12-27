"""Study 193. Forecast integer turns from thirteen rounded readings."""
from collections import Counter
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import floor
from pathlib import Path


HERE = Path(__file__).resolve().parent
USED = [(1,1)]+[(s,t) for s in range(6,11) for t in
                 ((1,) if s==6 else (1,3) if s==7 else (1,3,s-2))]


def save(name,columns,rows):
    with (HERE/(name+".csv")).open("w",newline="") as src:
        out = csv.writer(src,lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)


def mask(gaps,signs):
    x = []
    for g,a in zip(gaps,signs,strict=True):
        assert 11<=g<=18
        x.extend(int(j in (0,2 if a=="+" else 4,6)) for j in range(g))
    return x


def counts(x,b):
    v = [0]*len(x)
    yield v
    for j in range(b):
        v = [z+x[i-j] for i,z in enumerate(v)]
        yield v


def paired(H,s,t):
    return sum(a*a*b for a,b in zip(H[s],H[t],strict=True))


@lru_cache(None)
def lower(d,t):
    q = Counter()
    for v in product(range(d+1),range(d+1),range(d+1-t,d+1)):
        a,b,c = sorted(v)
        if c-a<d:
            q[c-a,b-a if a<b<c else 0] += 1
    return q


def decode(raw):
    def nearest(a,v,d):
        return v+d*floor(Q(a-v,d)+Q(1,2))
    m = nearest(raw[1,1],0,3)
    T = Counter({(0,0):m,(2,0):m//3,(4,0):m//3})
    for d in range(5,10):
        def read(t):
            return raw[d+1,t]-sum(x*T[k] for k,x in lower(d,t).items())
        A = nearest(read(1),0,1)
        if d<=6:
            S = 0 if d==5 else m//3
        else:
            B = nearest(read(d-1),A+2*((2*A)%3),6)
            S = (B-A)//2
        T[d,0] = (A-2*S)//3
        if d==9:
            for j,p in ((4,2),(5,5)):
                T[d,j] = T[5,0]-T[7,p]
                S -= T[d,j]
        if d>=6:
            T[d,d-2] = (nearest(read(3),A,2)-A)//2
            T[d,2] = S-T[d,d-2]
    return T


def target(T):
    a,b,c,d = (T[j,2]-T[j,j-2] for j in range(6,10))
    return a,b,c,d,a+c+d


def direct(x):
    return {(d,j):sum(a*x[i+d-len(x)]*x[i+j-len(x)] for i,a in enumerate(x))
            for d in range(10) for j in range(max(1,d))}


def cases():
    assert len(USED)==13
    for k in (1,2):
        for gaps in product(range(11,19),repeat=k):
            for signs in product("+-",repeat=k):
                x = mask(gaps,signs)
                H = list(counts(x,10))
                truth = direct(x)
                for direction in (0,1,-1,2):
                    raw = {}
                    for i,(s,t) in enumerate(USED):
                        sign = (-1)**i if direction==2 else direction
                        raw[s,t] = paired(H,s,t)+Q(sign*99*s*s*t,30000)
                    T = decode(raw)
                    assert all(T[j]==v for j,v in truth.items())
                assert T[5,0]==gaps.count(11)
                index = [1 if v=="+" else -1 for v in signs]
                W = sum(index[j]+index[(j+1)%k] for j,g in enumerate(gaps) if g not in (12,13))//2
                assert W==target(T)[-1]
                yield "-".join(map(str,gaps)),"".join(signs),len(x),*target(T)


def pair(n):
    if n==69:
        return tuple(mask((13,14,14,14,14),signs) for signs in ("+++--","--+++"))
    k = 2*((n+1)//28) if n!=137 else 10
    q = k//2
    E = n+1-14*k
    center = 12 if n==137 else 14+E%2
    extra = 0 if n==137 else E//2
    ds = [14]*(q-1)
    for j in range(1,5):
        ds[-j] += min(4,extra)
        extra -= min(4,extra)
    assert extra==0
    gaps = [13]+ds+[center]+ds[::-1]
    suffix = "+"*(q-2)+"-"*(q-2)
    x,y = mask(gaps,"++-"+suffix+"-"),mask(gaps,"--+"+suffix+"+")
    assert len(x)==len(y)==n
    assert y==[x[(19-i)%n] for i in range(n)]
    return x,y


def observed(n,x,y):
    K = 2*n//3
    U,V = [list(counts(r,K)) for r in (x,y)]
    changes = [[i for i in range(n) if X[i]!=Y[i]] for X,Y in zip(U,V,strict=True)]
    best = {0:(Q(0),0,0),1:(Q(0),0,0),2:(Q(0),0,0)}
    through9 = True
    for s in range(1,K+1):
        A,B = U[s],V[s]
        sq = [(i,A[i]*A[i]-B[i]*B[i]) for i in changes[s]]
        for t in range(1,s+1):
            C,D = U[t],V[t]
            diff = sum(j*C[i] for i,j in sq)+sum(B[i]**2*(C[i]-D[i]) for i in changes[t])
            if not diff:
                continue
            if s<10:
                through9 = False
            score = Q(abs(diff),s*s*t)
            for j in (0,1 if s<=10 else 2):
                if score>best[j][0]:
                    best[j] = score,s,t
    return through9,(*best[1],*best[0],*best[2])


def forecast(x):
    return target(direct(x))[-1]


def bounds():
    for n in (69,137,671,672,698):
        x,y = pair(n)
        ok,data = observed(n,x,y)
        u,v = forecast(x),forecast(y)
        assert ok and abs(u-v)==2 and data[:3]==(Q(1,150),10,3)
        yield n,"primary",u,v,*data
        if n==69 and data[3]>Q(1,150):
            rings = [mask((13,14,14,14,14),a) for a in product("+-",repeat=5)]
            best = None
            count = 0
            for i,j in combinations(range(32),2):
                u,v = forecast(rings[i]),forecast(rings[j])
                if u==v:
                    continue
                ok,measured = observed(n,rings[i],rings[j])
                if ok:
                    count += 1
                    if best is None or measured[3]<best[0]:
                        best = measured[3],i,j,u,v,measured
            _,i,j,u,v,measured = best
            yield n,f"best-{i}-{j}-of-{count}",u,v,*measured


def controls():
    reference = None
    for n in range(671,699):
        x,y = pair(n)
        assert all(x[j%n]==y[j%n] for j in range(32,n-12))
        core = tuple(tuple(r[j] for j in range(-231,251)) for r in (x,y))
        if reference is None:
            reference = core
        assert core==reference
        high = mx = 0
        for s,(A,B) in enumerate(zip(counts(x,2*n//3),counts(y,2*n//3),strict=True)):
            if not s:
                continue
            dist = sum(abs(a-b) for a,b in zip(A,B,strict=True))
            assert dist<=16
            high = max(high,dist)
            center = 84 if s<=18 else 6*s+3*(1-(n-671))
            peak = max(abs(28*q-center) for q in (min(A),max(A),min(B),max(B)))
            assert peak<=126
            mx = max(mx,peak)
        yield "windows",n,high,mx
    for n in (69,137,671,672,698):
        x,y = pair(n)
        for a,b in ((x,y),(y,x)):
            A,B = list(counts(a,10)),list(counts(b,10))
            u,v = forecast(a),forecast(b)
            readings = {}
            for s,t in USED:
                P,R = paired(A,s,t),paired(B,s,t)
                assert abs(P-R)==(2 if (s,t)==(10,3) else 0)
                for frac in (99,101):
                    readings.setdefault(frac,{})[s,t] = P+Q(frac*(R-P),200)
            assert target(decode(readings[99]))[-1]==u
            assert target(decode(readings[101]))[-1]==v
            yield "swap",n,u,v
    for n in (69,137,1000003):
        yield "precision",n,n*(2*n//3)**2*(n//3),300*n


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("cases","gaps signs n c6 c7 c8 c9 winding",cases())
    save("bounds","n sample X Y ten s10 t10 full s t extra s_extra t_extra",bounds())
    save("controls","test n a b",controls())
