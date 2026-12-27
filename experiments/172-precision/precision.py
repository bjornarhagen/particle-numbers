"""Study 172. Decode the retained paired readings at the sharp error bound."""
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import combinations
from math import lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent


def save(name,head,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(head.split())
        out.writerows(rows)


def masks(n,k=None):
    if k is None:
        candidates = range(1<<n)
    else:
        candidates = (1+sum(1<<i for i in rest) for rest in combinations(range(1,n),k-1))
    for x in candidates:
        if all(x<=((x>>i)|(x&((1<<i)-1))<<(n-i)) for i in range(1,n)):
            yield x


def width(n):
    return 2*n//3


def retained(n,s,t):
    return t==1 or t==s or t<=n-s-int(n%3!=0)


def readings(n,x):
    # At most 200 binary sites. Pack sums over t in base 2^32.
    assert n**4<1<<32
    v = [0]*n
    coded = [0]*n
    out = {}
    for s in range(1,width(n)+1):
        v = [z+(x>>j&1) for j,z in enumerate(v[-1:]+v[:-1])]
        coded = [(u<<32)+z for u,z in zip(coded,v,strict=True)]
        q = sum(z*z*u for z,u in zip(v,coded,strict=True))
        for t in range(s,0,-1):
            out[s,t] = q&0xffffffff
            q >>= 32
        assert q==0
    return out


def deck(n,x):
    lag = [((x|x<<n)>>k)&((1<<n)-1) for k in range(n)]
    # Re-index so column j represents x[i-j].
    lag = [lag[0]]+lag[:0:-1]
    return bytes((x&r&q).bit_count() for r in lag for q in lag)


def nearest(z,den,r,step):
    return r+step*((2*z+(step-2*r)*den)//(2*step*den))


def decode(n,data,den):
    # Input entries have already been unscaled and share denominator den.
    # No access to the true readings or any discarded coordinate.
    K = width(n)
    m = nearest(data[1,1],den,0,1)
    D = {(0,0):0}
    C = [m]+[None]*(n-1)
    for s in range(1,K+1):
        D[s,0] = 0
        D[s,1] = nearest(data[s,1],den,0,1)
        D[s,s] = nearest(data[s,s],den,s*m,6)
        if s>1:
            p = D[s,s]-2*D[s-1,s-1]+D[s-2,s-2]
            z = D[s,1]-D[s-1,1]-p//3
            C[s-1] = C[1-s] = z
    assert all(v is not None for v in C)
    parity = [0]*K
    for s in range(1,K+1):
        r = 0
        for j in range(K):
            parity[j] ^= C[s-1-j]&1
            r ^= parity[j]
            if 0<j<s-1 and (s,j+1) in data:
                D[s,j+1] = nearest(data[s,j+1],den,r,2)
    T = [[None]*n for _ in range(n)]
    def put(p,q,z):
        assert 0<=z<=m
        for i,j in ((p,q),((-p)%n,(q-p)%n),((-q)%n,(p-q)%n)):
            assert T[i][j] in (None,z)
            T[i][j] = T[j][i] = z
    for d in range(n):
        put(d,0,C[d])
    for d in range(1,K):
        for j in range(1,d):
            if (d+1,j+1) not in D:
                continue
            z = (D[d+1,j+1]-D[d+1,j]-D[d,j+1]+D[d,j-1]+D[d-1,j]-D[d-1,j-1])
            assert z%2==0
            put(d,j,z//2)

        s = d+1
        c = n-d
        if n%3 and d>=c:
            a = d-c+1
            row = T[a]
            assert [k for k,v in enumerate(row) if v is None]==[d+1]
            put(d,c-1,m*C[a]-sum(v or 0 for v in row))
        need = [j for j in range(1,d) if T[d][j] is None]
        assert len(need)<=1
        total = (D[s,s]-2*D[d,d]+D[d-1,d-1])//6-C[d]
        if need:
            put(d,need[0],total-sum(v or 0 for v in T[d][1:d]))
        assert sum(T[d][1:d])==total
    for d in range(1,n):
        row = T[d]
        need = [k for k,v in enumerate(row) if v is None]
        if need:
            z,r = divmod(m*C[d]-sum(v or 0 for v in row),len(need))
            assert not r
            put(d,need[0],z)
        assert None not in row
    return bytes(v for row in T for v in row)


def distances():
    for n in range(6,14):
        full = {}
        K,h = width(n),n//3
        total = 0
        mult = lcm(*range(1,K+1))**3
        for x in masks(n):
            total += 1
            key = deck(n,x)
            entries = readings(n,x)
            row = [v*(mult//(s*s*t)) for (s,t),v in entries.items()]
            assert full.setdefault(key,row)==row
        keep = [retained(n,s,t) for s,t in entries]
        a,b = Counter(),Counter()
        for u,v in combinations(full.values(),2):
            diffs = [abs(z-y) for z,y in zip(u,v,strict=True)]
            a[max(diffs)] += 1
            b[max(d for d,yes in zip(diffs,keep,strict=True) if yes)] += 1
        assert min(a)==min(b)==2*mult//(K*K*h)
        yield n,total,len(full),F(min(a),n*mult),a[min(a)],F(min(b),n*mult),b[min(b)]


def witnesses():
    for n in range(6,201):
        K,h = width(n),n//3
        a,b,c = h-1,K-h,n-K+1
        x = readings(n,1 | 1<<a | 1<<(K-1))
        y = readings(n,1 | 1<<b | 1<<(K-1))
        gap = {(s,t):F(abs(v-y[s,t]),n*s*s*t) for (s,t),v in x.items() if v!=y[s,t]}
        assert set(gap)=={(K,t) for t in range(h,b+1)}
        assert all(z==F(2,n*K*K*t) for (s,t),z in gap.items())
        kept = sum(retained(n,s,t) for s,t in x)
        maximum = gap.pop((K,h))
        yield n,K,a,b,c,kept,h,maximum,max(gap.values(),default=0)


def large(sample):
    if sample=="six":
        yield from masks(27,6)
        return
    w = "0"*42+"11101" if sample=="run" else "".join("0"*s+"1" for s in (9,10,11,13))
    for text in (w,w[::-1]):
        x = length = 0
        for i,j in zip(text,text[1:]+text[0],strict=True):
            x |= 1<<length
            length += 3+int(i)-2*int(j)
        assert length==137
        yield x


def margins():
    for tag,n in [("all",j) for j in range(6,14)]+[("six",27),("run",137),("spread",137)]:
        K,h = width(n),n//3
        den = 100*K*K*h
        count = 0
        sample = masks(n) if tag=="all" else large(tag)
        for x in sample:
            count += 1
            true = deck(n,x)
            used = {(s,t):v for (s,t),v in readings(n,x).items() if retained(n,s,t)}
            for sign in (-1,1):
                d = {(s,t):den*v+sign*99*(-1)**(s+t)*s*s*t for (s,t),v in used.items()}
                assert decode(n,d,den)==true

        pivot = readings(n,1|1<<(h-1)|1<<(K-1))[K,h]
        for sign in (-1,1):
            z = den*pivot+sign*101*K*K*h
            assert nearest(z,den,pivot%2,2)==pivot+2*sign
        yield tag,n,count,len(used),F(1,n*K*K*h),count*2,pivot


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("distances","n rings tables full_gap full_pairs sparse_gap sparse_pairs",distances())
    save("witnesses","n K a b c retained first gap gap_without",witnesses())
    save("margins","case n rings retained epsilon recovered pivot",margins())
