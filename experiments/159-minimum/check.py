"""Challenge 159 by matching binary windows and their exact polynomial roots."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from itertools import accumulate, combinations
from math import comb, gcd, lcm
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def read(name,columns):
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==columns.split()
        yield from data


def check(data,*values):
    row = next(data)
    assert row==list(map(str,values)),(row,values)


def rotations(s):
    return (s[j:]+s[:j] for j in range(len(s)))


def classify(n,k):
    # Gap compositions with a longest gap first.
    def parts(slots,gaps,w):
        cap = w[0]
        if not gaps:
            if not slots and w==max(rotations(w)):
                yield w
            return
        for j in range(max(1,slots-(gaps-1)*cap),min(cap,slots-gaps+1)+1):
            yield from parts(slots-j,gaps-1,w+(j,))
    groups = defaultdict(list)
    for g in range((n+k-1)//k,n-k+2):
        for w in parts(n-g,k-1,(g,)):
            points = tuple(accumulate(w[:-1],initial=0))
            distances = sorted(min(j-i,n+i-j) for i,j in combinations(points,2))
            groups[tuple(sorted(w)),tuple(distances)].append(points)
    fixed = 0
    for j in range(n):
        r = gcd(j,n)
        if k%(n//r)==0:
            fixed += comb(r,k//(n//r))
    assert sum(map(len,groups.values()))*n==fixed
    return groups


def normalize(p):
    while p and p[-1]==0:
        p.pop()
    if not p:
        return ()
    while p[0]==0:
        p.pop(0)
    # Divide by r-1 until the endpoint is not a root.
    while sum(p)==0:
        p = list(accumulate(reversed(p[1:])))[::-1]
    g = gcd(*p)*(-1 if p[0]<0 else 1)
    if g!=1:
        p = [c//g for c in p]
    if all(x>=0 for x in accumulate(p)):
        return (1,)
    # Nonnegative coefficients after r=x/(1+x) exclude any interior root.
    d = len(p)-1
    if all(sum(p[j]*comb(d-j,i-j) for j in range(i+1))>=0 for i in range(d+1)):
        return (1,)
    return tuple(p)


def common(p,q):
    # Exact polynomial Euclidean algorithm over the rationals.
    if p==(1,) or q==(1,):
        return (1,)
    a,b = list(map(Fraction,p)),list(map(Fraction,q))
    while b:
        while len(a)>=len(b):
            mul = a.pop()/b[-1]
            for j,v in enumerate(reversed(b[:-1]),1):
                a[-j] -= mul*v
            while a and not a[-1]:
                a.pop()
        a,b = b,a
    factor = lcm(*(x.denominator for x in a))
    return normalize([int(x*factor) for x in a])


def match(word,others,options):
    result = set()
    for other in others:
        m = max(word,other).bit_length()
        poly = normalize([((word>>i)&1)-((other>>i)&1) for i in range(m)])
        assert poly
        if poly==(1,):
            continue
        for old in options:
            shared = common(old,poly) if old else poly
            if shared!=(1,):
                result.add(shared)
    return result


def windows(n,points):
    # For each marked site encode two laps of binary digits in tap order.
    words = [sum(1<<((i-j)%n) for j in points) for i in points]
    return [w | (w<<n) for w in words]


def ambiguous(n,u,v):
    # F_t(z)-F_(t-1)(rz) gives the histogram at current marks.
    # Each unmatched word at a mark needs a partner at the same r.
    options = {()}
    for t in range(1,2*n+1):
        mask = (1<<t)-1
        a = sorted(w&mask for w in u)
        b = sorted(w&mask for w in v)
        if a==b:
            continue
        x,y = Counter(a),Counter(b)
        left,right = x-y,y-x
        for p,q in ((left,right),(right,left)):
            for word in p:
                options = match(word,q,options)
                if not options:
                    return False
    return True


def finite(details):
    data = read("small","n k classes compared unresolved masks")
    total = 0
    for n,k in ((14,7),(16,7),(16,8),(19,7),(28,7)):
        groups = classify(n,k)
        comparisons = 0
        for rows in groups.values():
            if len(rows)<2:
                continue
            for x,y in combinations(map(lambda p:windows(n,p),rows),2):
                assert not ambiguous(n,x,y),(n,x,y)
                comparisons += 1
        size = sum(map(len,groups.values()))
        check(data,n,k,size,comparisons,0,"")
        if details:
            print("159",n,k,size,comparisons)
        total += comparisons
    assert next(data,None) is None
    return total


def lower(n):
    if n in (19,28):
        return 8
    return 6 if n%3==0 else 7


def examples():
    data = read("examples","n k u v a b c x y")
    for n in [15,*range(17,201)]:
        row = list(map(int,next(data)))
        z,k,u,v,a,b,c,x,y = row
        assert n==z==c*u+b*v and lower(n)==k==u+v
        assert x<y and min(u,v)>=3 and 0<a<b<c
        d = b+c-a
        alphabet = {c:(0,0),b:(1,1),a:(0,1),d:(1,0)}
        values,labels = [],[]
        for mask in x,y:
            assert 0<mask<1<<n and mask.bit_count()==k
            bits = tuple((mask>>i)&1 for i in range(n))
            assert bits==min(rotations(bits),key=lambda w:w[::-1])
            positions = [i for i,x in enumerate(bits) if x]
            gaps = [j-i for i,j in zip(positions,positions[1:]+[n+positions[0]])]
            edges = [alphabet[g] for g in gaps]
            assert all(q[0]==edges[i-1][1] for i,q in enumerate(edges))
            tags = tuple(i for i,j in edges)
            assert tags.count(0)==u and tags.count(1)==v
            labels.append(tags)
            by_site = dict(zip(positions,tags,strict=True))
            values.append(Counter((by_site[i],by_site[j],(j-i)%n)
                                  for i in by_site for j in by_site))
        assert values[0]==values[1]
        assert min(rotations(labels[0]))==min(rotations(labels[1][::-1]))
        assert min(rotations(labels[0]))!=min(rotations(labels[1]))
    assert next(data,None) is None


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    examples()
    total = finite("--details" in sys.argv)
    print("159 verified 185 constructions and ruled out",total,
          "pairs passing the gap and lag tests")
