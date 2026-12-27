"""Check study 172 by cyclic classes, equation elimination and bit counts."""
from collections import Counter, defaultdict, deque
import csv
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent


def csvrows(name,header):
    with (HERE/(name+".csv")).open() as stream:
        r = csv.reader(stream)
        assert next(r)==header.split()
        yield from r


def check(rows,*expected):
    actual = next(rows)
    assert actual==list(map(str,expected)),(actual,expected)


def coordinates(n):
    # Generate the retained set directly. Each member is an ordered pair.
    h = n//3
    K = 2*h+(n%3==2)
    keep = {(s,t) for s in range(1,K+1) for t in range(1,s+1)
            if t in (1,s) or s+t<n or (s+t==n and n%3==0)}
    return K,h,keep


def eliminate(n,K,keep):
    # One unknown per cyclic class of distinct positive gaps. First
    # mark those obtained by direct differences. For the others use
    # every row sum and every pair marginal as equations with strictly
    # positive multiplicities. Peel equations with one variable left.
    computed = set()
    terms = defaultdict(set)
    uses = defaultdict(set)
    for d in range(2,n):
        c = n-d
        for j in range(1,d):
            a,b = j,d-j
            key = min((a,b,c),(b,c,a),(c,a,b))
            if d<K:
                coords = ((d+1,j+1),(d+1,j),(d,j+1),(d,j-1),(d-1,j),(d-1,j-1))
                if all(t==0 or (s,t) in keep for s,t in coords):
                    computed.add(key)
                uses[key].add(("row",d))
            uses[key].add(("lag",j))
    for key,ids in uses.items():
        if key not in computed:
            for row in ids:
                terms[row].add(key)
    queue = deque(terms)
    while queue:
        row = queue.popleft()
        if len(terms[row])==1:
            key = next(iter(terms[row]))
            computed.add(key)
            for eq in uses[key]:
                terms[eq].remove(key)
                queue.append(eq)
    assert set(uses)==computed


def count_grid(n,points,K):
    z = sum(1<<j for j in points)
    w = z | z<<n
    rows = []
    out = {}
    for s in range(1,K+1):
        v = [(w>>(i+n-s)&((1<<s)-1)).bit_count() for i in range(n)]
        rows.append(v)
        r = [j*j for j in v]
        for t,u in enumerate(rows,1):
            out[s,t] = sum(map(int.__mul__,r,u))
    return out


def representatives(n,k):
    seen = set()
    for points in combinations(range(n),k):
        if points in seen:
            continue
        yield points
        for s in range(n):
            seen.add(tuple(sorted((j+s)%n for j in points)))
    assert len(seen)==comb(n,k)


def distances():
    rows = csvrows("distances","n rings tables full_gap full_pairs sparse_gap sparse_pairs")
    for n in range(6,14):
        K,h,keep = coordinates(n)
        seen,T = {},{}
        total = 0
        for k in range(n+1):
            for points in representatives(n,k):
                total += 1
                coords = count_grid(n,points,K)
                key = tuple(coords.values())
                triples = Counter(((p-q)%n,(p-r)%n)
                                  for p in points for q in points for r in points)
                deck = tuple(sorted(triples.items()))
                assert T.setdefault(deck,key)==key
                assert seen.setdefault(key,deck)==deck
        full = sparse = 0
        weights = [(K*K*h,2*s*s*t,(s,t) in keep) for s,t in coords]
        for x,y in combinations(seen,2):
            big = equal = high = False
            for u,v,(R,scale,used) in zip(x,y,weights,strict=True):
                d = abs(u-v)*R
                if d>scale:
                    high = True
                    if used:
                        big = True
                        break
                elif used and d==scale:
                    equal = True
            assert equal or big
            full += not high
            sparse += not big
        gap = F(2,n*K*K*h)
        assert full and sparse
        check(rows,n,total,len(T),gap,full,gap,sparse)
    assert next(rows,None) is None


def witnesses():
    rows = csvrows("witnesses","n K a b c retained first gap gap_without")
    for n in range(6,201):
        K,h,keep = coordinates(n)
        R = h*K*K
        assert K-1>=n//2
        for s,t in keep:
            if t==1:
                assert 2*s*s<=R
            elif t==s:
                assert s**3<=3*R
            else:
                assert s*s*t<=R
        eliminate(n,K,keep)
        a,b,c = h-1,h+(n%3==2),h+1+(n%3>0)
        X,Y = [count_grid(n,v,K) for v in ((0,a,a+b),(0,b,a+b))]
        lost = F(0)
        for (s,t),z in X.items():
            gap = abs(z-Y[s,t])
            assert gap==2*int(s==K and a<t<=b)
            if gap and (s,t)!=(K,h):
                lost = max(lost,F(gap,n*s*s*t))
        assert lost==(F(2,n*K*K*(h+1)) if n%3==2 else 0)
        check(rows,n,K,a,b,c,len(keep),a+1,F(2,n*R),lost)
    assert next(rows,None) is None


def samples(tag,n):
    if tag=="all":
        for k in range(n+1):
            yield from representatives(n,k)
    elif tag=="six":
        yield from representatives(n,6)
    elif tag=="run":
        for end in ((1,2,2,4,1,4),(1,4,1,2,2,4)):
            gaps = (3,)*41+end
            yield [sum(gaps[:i]) for i in range(len(gaps))]
    else:
        blocks = [(3,)*(k-1)+(1,4) for k in (9,10,11,13)]
        for order in (blocks,blocks[::-1]):
            gaps = sum(order,())
            yield [sum(gaps[:i]) for i in range(len(gaps))]


def margins():
    rows = csvrows("margins","case n rings retained epsilon recovered pivot")
    for case,n in [("all",j) for j in range(6,14)]+[("six",27),("run",137),("spread",137)]:
        K,h,keep = coordinates(n)
        den = K*K*h*100
        count = 0
        for points in samples(case,n):
            count += 1
            key = count_grid(n,points,K)
            z = set(points)
            C = [sum((i-j)%n in z for i in z) for j in range(K)]
            for s in range(1,K):
                v = key[s+1,s+1]-2*key[s,s]+key.get((s-1,s-1),0)
                assert 3*C[s]==3*(key[s+1,1]-key[s,1])-v
            par = [0]*K
            for s in range(1,K+1):
                v = 0
                for j in range(K):
                    par[j] ^= C[abs(s-1-j)]&1
                    v ^= par[j]
                    t = j+1
                    if (s,t) in keep:
                        y = key[s,t]
                        assert v==y%2
                        if s==t:
                            assert (y-s*len(points))%6==0
                        period = 1 if t==1 else 6 if t==s else 2
                        assert 198*s*s*t<period*den
        pivot = count_grid(n,(0,h-1,K-1),K)[K,h]
        for direction in (-1,1):
            u = den*pivot+101*direction*K*K*h
            assert abs(u-den*pivot)>den
            assert abs(u-den*(pivot+2*direction))<den
        check(rows,case,n,count,len(keep),F(1,n*K*K*h),2*count,pivot)
    assert next(rows,None) is None


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    distances()
    witnesses()
    margins()
    print("172 checked all distances through 13, 195 recovery systems and all margin tests")
