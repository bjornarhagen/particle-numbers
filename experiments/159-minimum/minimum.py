"""Determine the minimum marks for a full-histogram ambiguity."""
from collections import defaultdict
import csv
from itertools import accumulate, combinations
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASES = ((14,7),(16,7),(16,8),(19,7),(28,7))


def save(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as out:
        writer = csv.writer(out,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def candidates(n,k):
    groups = defaultdict(list)
    for tail in combinations(range(1,n),k-1):
        bits = 1+sum(1<<i for i in tail)
        if not all(bits<=(bits>>i | (bits&((1<<i)-1))<<(n-i)) for i in tail):
            continue
        points = (0,*tail)
        gaps = tuple(sorted(b-a for a,b in zip(points,(*tail,n))))
        doubled = bits|(bits<<n)
        lags = tuple((bits&(doubled>>t)).bit_count() for t in range(1,n//2+1))
        groups[gaps,lags].append(points)
    return groups


def primitive(p):
    while p and not p[-1]:
        p.pop()
    if not p:
        return []
    d = gcd(*p)
    return [x//d for x in p]


def open_interval(p):
    p = primitive(p)
    if not p:
        return ()
    while not p[0]:
        p.pop(0)
    if p[-1]<0:
        p = [-v for v in p]
    while sum(p)==0:
        # Divide by 1-x. The sign of the polynomial is irrelevant.
        p = list(accumulate(p[:-1]))
    partial = list(accumulate(p))
    if min(partial)>=0 or max(partial)<=0:
        return (1,)
    return tuple(p if p[-1]>0 else [-v for v in p])


def remainder(a,b):
    # Integer pseudo-remainder with positive scaling at each step.
    p = list(a)
    while len(p)>=len(b):
        lead,offset = p[-1],len(p)-len(b)
        if b[-1]<0:
            lead = -lead
        p = [v*abs(b[-1]) for v in p]
        for j,u in enumerate(b):
            p[offset+j] -= lead*u
        p = primitive(p)
    return tuple(p)


def intersect(a,b):
    if not b:
        return a
    while b:
        a,b = b,remainder(a,b)
    return open_interval(list(a))


def roots(p):
    if not p:
        return -1
    chain = [p,tuple(i*x for i,x in enumerate(p) if i)]
    while chain[-1]:
        chain.append(tuple(-v for v in remainder(*chain[-2:])))
    def changes(row):
        clean = [v>0 for v in row if v]
        return sum(a!=b for a,b in zip(clean,clean[1:]))
    return changes(row[0] for row in chain if row)-changes(sum(row) for row in chain)


def unpack(integer,bits):
    scale = 1<<bits
    half = scale//2
    coefficients = []
    while integer:
        integer,digit = divmod(integer+half,scale)
        coefficients.append(digit-half)
    return open_interval(coefficients)


def levels(n,points):
    # P_i evaluated at 2^32, grouped by ordered lag of its marked partner.
    # A coefficient in any tested sum is at most k^(k+1).
    k = len(points)
    assert k**(k+1)<1<<31
    by_lag = [[] for _ in range(n)]
    for i in points:
        distances = [(i-j)%n for j in points]
        value = sum(1<<(32*l) for l in distances)
        for l in distances:
            by_lag[l].append(value)
    return by_lag


def full(n,x,y,g):
    # Additional necessary power sums on finite registers, when needed.
    bits = (n*(2*n)**n).bit_length()+2
    rings = [[0]*n,[0]*n]
    for t in range(2*n):
        for points,row in zip((x,y),rings,strict=True):
            for i in points:
                row[(i+t)%n] += 1<<(t*bits)
        u,v = rings
        if sorted(u)==sorted(v):
            continue
        for power in range(2,n+1):
            val = sum(z**power for z in u)-sum(z**power for z in v)
            if val:
                g = intersect(g,unpack(val,bits))
                if g==(1,):
                    return g
    return g


def constrain(n,x,y,left,right):
    order = sorted((l for l in range(n) if left[l]),key=lambda l:len(left[l]))
    g = ()
    for s in range(1,len(x)+1):
        for l in order:
            value = sum(v**s for v in left[l])-sum(v**s for v in right[l])
            if value:
                g = intersect(g,unpack(value,32))
                if g==(1,):
                    return g
        if g and not roots(g):
            return (1,)
    return full(n,x,y,g)


def small():
    for n,k in CASES:
        groups = candidates(n,k)
        total = sum(map(len,groups.values()))
        checked = 0
        unknown = []
        for group in groups.values():
            if len(group)<2:
                continue
            data = {x:levels(n,x) for x in group}
            for x,y in combinations(group,2):
                checked += 1
                g = constrain(n,x,y,data[x],data[y])
                if roots(g):
                    masks = sorted(sum(1<<i for i in marks) for marks in (x,y))
                    unknown.append(f"{masks[0]}-{masks[1]}")
        yield n,k,total,checked,len(unknown)," ".join(sorted(unknown))


def design(n):
    if n==19:
        return 3,5,2,3
    if n==28:
        return 4,4,2,5
    if n in (22,25):
        return 4,3,(n-16)//3,4
    if n%3==0:
        return 3,3,2,n//3-2
    b = 2 if n%3==2 else 4
    return 3,4,b,(n-4*b)//3


def example(n):
    u,v,b,c = design(n)
    assert n==c*u+b*v and 1<b<c and min(u,v)>=3
    w = "0"*(u-1)+"1"*(v-1)+"01"
    masks = []
    profiles = []
    for labels in (w,w[::-1]):
        times = [((c,1),(c+b-1,b))[int(i)][int(j)]
                 for i,j in zip(labels,labels[1:]+labels[0])]
        assert sum(times)==n
        marks = dict(zip(accumulate(times[:-1],initial=0),labels,strict=True))
        masks.append(min(sum(1<<((i-j)%n) for i in marks) for j in marks))
        profiles.append(sorted(((i-j)%n,x,y) for i,x in marks.items() for j,y in marks.items()))
    assert profiles[0]==profiles[1] and masks[0]!=masks[1]
    return n,u+v,u,v,1,b,c,*sorted(masks)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("small","n k classes compared unresolved masks",small())
    save("examples","n k u v a b c x y",(example(n) for n in range(15,201) if n!=16))
