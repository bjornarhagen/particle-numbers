"""Independent six-mark census using shifted masks and sign variations."""
from collections import Counter
import csv
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, groupby, product
from math import comb, gcd, lcm
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def records(name,columns):
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==columns.split()
        return list(data)


def family(a,b,c):
    n = 3*(b+c)
    d = b+c-a
    return n,(0,c,c+a,c+a+d,c+2*a+d,c+2*a+d+b),(0,a,a+d,a+d+c,2*a+d+c,2*a+d+c+b)


def unsigned_product(a,b,c):
    # Encode the three exponents of x,y,z as digits in base n+1.
    n,X,Y = family(a,b,c)
    u = n+1
    observed = Counter()
    for sign,marks in ((1,X),(-1,Y)):
        for x,y,z in combinations(marks,3):
            i,j,k = y-x,z-y,n+x-z
            for _ in range(3):
                observed[i+u*j+u*u*k] += sign
                i,j,k = j,k,i
    expected = {a*(1+u+u*u):1}
    d = b+c-a
    for x,y in ((1,u),(u,u*u),(u*u,1)):
        acc = Counter()
        for key,weight in expected.items():
            acc[key+x*d] += weight
            acc[key+x*c+y*(b-a)] -= weight
            acc[key+x*(c-a)+y*b] -= weight
            acc[key+y*d] += weight
        expected = acc
    assert observed==expected


def brackets():
    cases = [(1,2,c) for c in [3,5,7,13,21,55,137]]+[(3,4,5),(6,8,10)]
    bounds = []
    for row,abc in zip(records("limits","a b c n lower denominator"),cases,strict=True):
        a,b,c,n,p,q = map(int,row)
        assert (a,b,c)==abc and n==3*(b+c) and q==10**12
        lo,hi = Fraction(p,q),Fraction(p+1,q)
        def sign(r):
            return (1-r**(b-a))/(1-r**(c-a))-r**b
        assert 0<lo<hi<1 and sign(lo)>0>sign(hi)
        bounds.append((lo,hi))
    for left,right in zip(bounds[:6],bounds[1:7],strict=True):
        assert right[1]<=left[0]
    for lower,_ in bounds[:-2]:
        # The bracket can straddle the limiting irrational.
        high = lower+Fraction(1,10**12)
        assert high**2+high>1
    assert bounds[-1][0]**2<bounds[-2][1] and bounds[-2][0]<bounds[-1][1]**2


def minimum(n,marks):
    return min(sum(1<<((x-y)%n) for x in marks) for y in marks)


def masks(n):
    # Choose the largest gap first and fill the other five.
    def finish(positions,bound):
        remaining = 6-len(positions)
        gap = n-positions[-1]
        if remaining==0:
            assert 1<=gap<=bound
            yield minimum(n,positions)
            return
        for i in range(max(1,gap-bound*remaining),min(bound,gap-remaining)+1):
            yield from finish(positions+(positions[-1]+i,),bound)

    rings = set()
    for bound in range((n+5)//6,n-4):
        rings.update(finish((0,bound),bound))
    # Count fixed subsets under each possible rotation.
    fixed = 0
    for step in range(n):
        cycles = gcd(n,step)
        length = n//cycles
        if 6%length==0:
            fixed += comb(cycles,6//length)
    assert len(rings)*n==fixed
    return sorted(rings)


def equations(n,m):
    shifts = [(m>>s | m<<(n-s)) & ((1<<n)-1) for s in range(n)]
    result = []
    for w in range(1,n+1):
        endpoints = m & shifts[w%n]
        c = endpoints.bit_count()
        inner = [2*(endpoints & shifts[j]).bit_count() for j in range(w-1,0,-1)]
        result.append(bytes([c,*inner,c]))
    return tuple(result)


def normalize(p):
    """Return a primitive integer polynomial at the same interior roots."""
    p = list(p)
    while p and not p[-1]:
        p.pop()
    if not p:
        return ()
    while not p[0]:
        p.pop(0)
    while not sum(p):
        for j in range(len(p)-1,0,-1):
            p[j-1] += p[j]
        p.pop(0)
    scale = lcm(*(v.denominator for v in p))
    z = [int(scale*v) for v in p]
    content = gcd(*z)*(1 if z[-1]>0 else -1)
    return tuple(v//content for v in z)


def divide(a,b):
    p = list(map(Fraction,a))
    q = [0]*(len(a)-len(b)+1)
    while len(p)>=len(b):
        d = len(p)-len(b)
        q[d] = p[-1]/b[-1]
        for j,c in enumerate(b):
            p[d+j] -= q[d]*c
        while p and not p[-1]:
            p.pop()
    return q,p


@lru_cache(32768)
def intersect(a,b):
    u,v = a,normalize(b)
    while v:
        _,r = divide(u,v)
        u,v = v,normalize(r)
    return u


@lru_cache(32768)
def variation(p):
    # Coefficients of (1+t)^d p(t/(1+t)). Positive t spans (0,1).
    d = len(p)-1
    last,count = 0,0
    for i in range(d+1):
        v = sum(p[j]*comb(d-j,i-j) for j in range(i+1))
        if v:
            count += int(last*v<0)
            last = v
    return count


def split(p):
    changes = variation(p)
    if changes<2:
        return changes
    left = [c<<(len(p)-1-j) for j,c in enumerate(p)]
    right = [sum(comb(j,k)*left[j] for j in range(k,len(p))) for k in range(len(p))]
    return split(normalize(left))+split(normalize(right))+int(not sum(left))


def distinct(p):
    if not p:
        return -1
    if variation(p)<2:
        return variation(p)
    repeated = intersect(p,tuple(i*v for i,v in enumerate(p) if i))
    q,rem = divide(p,repeated)
    assert not rem
    return split(normalize(q))


def delta(left,right):
    return tuple(x-y for x,y in zip(left,right,strict=True))


def candidates(data,k):
    """Compare classes in sorted order of their endpoint coefficients."""
    def visit(rows,at):
        if len(rows)<2:
            return
        if at==k-1:
            for x,y in combinations(rows,2):
                yield x,y,()
            return
        parts = [(u,list(g)) for u,g in groupby(rows,key=lambda m:data[m][at])]
        for _,group in parts:
            yield from visit(group,at+1)
        for (left,xs),(right,ys) in combinations(parts,2):
            p = delta(left,right)
            if not variation(p):
                continue
            first = normalize(p)
            for x,y in product(xs,ys):
                g = first
                for i in range(at+1,k-1):
                    a,b = data[x][i],data[y][i]
                    if a==b:
                        continue
                    poly = delta(a,b)
                    if not variation(poly):
                        break
                    g = intersect(g,poly)
                    if len(g)==1:
                        break
                else:
                    if distinct(g):
                        yield x,y,g

    yield from visit(sorted(data,key=data.get),0)


def polynomial(p):
    return " ".join(str(v) for v in p) or "0"


def verify_n(n):
    k = 2*n//3
    data = {m:equations(n,m) for m in masks(n)}
    known = {}
    if n%3==0:
        for a in range(1,n//3):
            for b in range(a+1,n//3):
                c = n//3-b
                if c<=b:
                    continue
                length,first,second = family(a,b,c)
                x,y = minimum(n,first),minimum(n,second)
                assert length==n and x!=y
                w = a+b+c
                assert data[x][:w-1]==data[y][:w-1]
                coeffs = [0]*(w+1)
                for j,sign in ((a,2),(b,-2),(a+b,-2),(b+c,2)):
                    coeffs[j] += sign
                assert delta(data[x][w-1],data[y][w-1])==tuple(coeffs)
                known.setdefault(tuple(sorted((x,y))),[]).append(f"{a}-{b}-{c}")
    rows = []
    for x,y,g in candidates(data,k):
        x,y = sorted((x,y))
        label = " ".join(known.get((x,y),[]))
        h = g
        for i in range(k-1,n):
            h = intersect(h,delta(data[x][i],data[y][i]))
        rev,sq = g,g
        for i in range(k-1):
            p = delta(data[x][i],data[y][i])
            rev = intersect(rev,p[::-1])
            sq = intersect(sq,tuple(v for c in p for v in (c,0)))
        lags = int(data[x][-1]==data[y][-1])
        rows.append((n,x,y,label,lags,polynomial(g),polynomial(h),
                     distinct(g),distinct(h),distinct(rev),distinct(sq)))
    counts = (n,k,len(data),len(data)*(len(data)-1)//2,len(known),len(rows),
              sum(p[7]==-1 for p in rows),*(sum(bool(p[i]) for p in rows) for i in (8,9,10)))
    return counts,sorted(rows)


def verify(details):
    unsigned_product(1,31,31**2)
    n,x,y = family(1,2,2)
    assert minimum(n,x)!=minimum(n,y)
    diff = [delta(a,b) for a,b in zip(equations(n,minimum(n,x)),
                                     equations(n,minimum(n,y)),strict=True)]
    assert not distinct(normalize(next(p for p in diff if any(p))))
    brackets()
    stats = records("sizes","n k classes comparisons predicted tied all_r permanent reverse square")
    pairs = records("pairs","n x y abc lags g_k g_all roots_k roots_all reverse square")
    verified = []
    for n,record in zip(range(6,31),stats,strict=True):
        totals,rows = verify_n(n)
        assert list(map(str,totals))==record,(n,totals,record)
        verified.extend([list(map(str,row)) for row in rows])
        if details:
            print("140",*totals,flush=True)
    assert verified==pairs
    print(f"140  Verified {sum(int(r[3]) for r in stats)} comparisons and {len(pairs)} ties")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    verify("--details" in sys.argv)
