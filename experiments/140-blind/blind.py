"""Find every exceptional six-mark comparison through length 30."""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import accumulate, combinations, product
from math import comb, gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent


def symbolic():
    # A distance is an integer linear combination of a,b,c.
    def add(*terms):
        return tuple(map(sum, zip(*terms, strict=True)))

    zero = (0,0,0)
    a,b,c,d = (1,0,0),(0,1,0),(0,0,1),(-1,1,1)
    left = Counter()
    pairs = Counter()
    for sign,ring in ((1,[c,a,d,a,b,d]),(-1,[a,d,c,a,b,d])):
        for j in range(6):
            start = ring[j:]+ring[:j]
            for k in range(1,6):
                pairs[add(*start[:k])] += sign
                for i in range(1,k):
                    term = (add(*start[:i]),add(*start[i:k]),add(*start[k:]))
                    left[term] += sign
    assert not any(pairs.values())
    terms = [(d,zero,1),(c,(-1,1,0),-1),((-1,0,1),b,-1),(zero,d,1)]
    right = Counter()
    for (x,y,i),(u,v,j),(s,t,k) in product(terms, repeat=3):
        right[add(a,x,t),add(a,y,u),add(a,v,s)] += i*j*k
    assert left == right


def limits():
    den = 10**12
    for a,b,c in [*((1,2,u) for u in (3,5,7,13,21,55,137)),(3,4,5),(6,8,10)]:
        d = b+c-a
        def value(p):
            return den**d - p**(b-a)*den**c - p**b*den**(c-a) + p**d
        lo,hi = 0,den-1
        while hi-lo>1:
            mid = (lo+hi)//2
            if value(mid)>0:
                lo = mid
            else:
                hi = mid
        assert value(lo)>0>value(hi)
        yield a,b,c,3*(b+c),lo,den


def primitive(coeffs):
    p = list(coeffs)
    while p and not p[-1]:
        p.pop()
    if not p:
        return ()
    den = gcd(*p)
    return tuple(v//den for v in p)


def reduce_open(p):
    # Normalize up to a nonzero constant and factors r and 1-r.
    p = primitive(p)
    if not p:
        return ()
    p = p[next(k for k,c in enumerate(p) if c):]
    while not sum(p):
        p = tuple(accumulate(p[:-1]))
    return p if p[-1]>0 else tuple(-c for c in p)


def remainder(a,b):
    # Preserve the sign of the true remainder for Sturm's rule.
    while len(a)>=len(b):
        off = len(a)-len(b)
        scale = abs(b[-1])
        multiplier = a[-1] if b[-1]>0 else -a[-1]
        p = [scale*c for c in a]
        for k,v in enumerate(b):
            p[k+off] -= multiplier*v
        a = primitive(p)
    return a


@lru_cache(16384)
def common(a,b):
    while b:
        a,b = b,remainder(a,b)
    return reduce_open(a)


def changes(seq):
    signs = [v>0 for v in seq if v]
    return sum(x!=y for x,y in zip(signs,signs[1:]))


@lru_cache(16384)
def roots(p):
    if not p:
        return -1  # Identically zero
    if len(p)==1:
        return 0
    assert p[0] and sum(p)
    chain = [p,tuple(i*c for i,c in enumerate(p) if i)]
    while True:
        r = remainder(*chain[-2:])
        if not r:
            break
        chain.append(tuple(-c for c in r))
    return changes(q[0] for q in chain)-changes(sum(q) for q in chain)


def difference(a,b):
    return tuple(x-y for x,y in zip(a,b,strict=True))


@lru_cache(32768)
def refine(g,p):
    # () is an unrestricted comparison and (1,) excludes the whole interval.
    if not any(p):
        return g
    # p(r) is a positive linear combination of coefficient prefix sums.
    partial = tuple(accumulate(p))
    if min(partial)>=0 or max(partial)<=0:
        return (1,)
    q = common(g,reduce_open(p))
    return q if roots(q) else (1,)


def canonical(gaps):
    return min(sum(1<<pos for pos in accumulate((0,*g[:-1])))
               for i in range(6) for g in [gaps[i:]+gaps[:i]])


def predicted(n):
    branches = {}
    for a,b,c in combinations(range(1,n//3),3):
        if 3*(b+c)!=n:
            continue
        d = b+c-a
        pair = sorted((canonical([c,a,d,a,b,d]),canonical([a,d,c,a,b,d])))
        branches.setdefault(tuple(pair),[]).append(f"{a}-{b}-{c}")
    return branches


def catalog(n):
    cache = {}
    for tail in combinations(range(1,n),5):
        marks = (0,*tail)
        m = sum(1<<i for i in marks)
        if any((m>>i | (m & ((1<<i)-1))<<(n-i))<m for i in tail):
            continue
        # Row w holds the coefficients contributing to E_w on this ring.
        table = [[0]*(w+1) for w in range(n+1)]
        doubled = marks+tuple(n+j for j in marks)
        for i in range(6):
            for j in range(i+1,i+6):
                w = doubled[j]-doubled[i]
                row = table[w]
                row[0] += 1
                row[w] += 1
                table[n][n-w] += 2
                for k in range(i+1,j):
                    row[doubled[j]-doubled[k]] += 2
        rows = [tuple(p) for p in table]
        yield m,tuple(cache.setdefault(row,row) for row in rows)


def search(table,deadline):
    """Group all pairs by their equations, removing branches without common roots."""
    visited = 0
    def parts(ids,j):
        out = defaultdict(list)
        for i in ids:
            out[table[i][j]].append(i)
        return out.items()

    def compare(a,b,j,g):
        nonlocal visited
        if j==deadline:
            visited += len(a)*len(b)
            for x,y in product(a,b):
                yield min(x,y),max(x,y),g
            return
        left,right = parts(a,j),parts(b,j)
        for (p,group),(q,other) in product(left,right):
            new = g if p==q else refine(g,difference(p,q))
            if new==(1,):
                visited += len(group)*len(other)
            else:
                yield from compare(group,other,j+1,new)

    def same(ids,j):
        nonlocal visited
        if len(ids)<2:
            return
        if j==deadline:
            visited += comb(len(ids),2)
            for x,y in combinations(ids,2):
                yield min(x,y),max(x,y),()
            return
        bins = parts(ids,j)
        for _,group in bins:
            yield from same(group,j+1)
        for (p,group),(q,other) in combinations(bins,2):
            g = refine((),difference(p,q))
            if g==(1,):
                visited += len(group)*len(other)
            else:
                yield from compare(group,other,j+1,g)

    yield from same(table,1)
    assert visited==comb(len(table),2)


def display(poly):
    return " ".join(map(str,poly)) if poly else "0"


def census(n):
    k = 2*n//3
    table = dict(catalog(n))
    names = predicted(n)
    pairs = []
    for x,y,g in sorted(search(table,k)):
        # Retain the actual polynomial even if no positive root survives.
        h = g
        for i in range(k,n+1):
            h = common(h,reduce_open(difference(table[x][i],table[y][i])))
        lags = int(all(a[0]==b[0] for a,b in zip(table[x],table[y],strict=True)))
        reverse = roots(common(g,g[::-1]))
        squared = tuple(c for v in g for c in (v,0))[:-1]
        twice = roots(common(g,squared))
        label = " ".join(names.get((x,y),[]))
        pairs.append((n,x,y,label,lags,display(g),display(h),
                      roots(g),roots(h),reverse,twice))
    fields = [sum(p[i]!=0 for p in pairs) for i in (8,9,10)]
    counts = (n,k,len(table),comb(len(table),2),len(names),len(pairs),
              sum(row[7]==-1 for row in pairs),*fields)
    return counts,pairs


def save(name,columns,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)


def main():
    symbolic()
    assert roots(reduce_open([1,-1,-1,1]))==0
    totals,all_pairs = [],[]
    for n in range(6,31):
        counts,pairs = census(n)
        totals.append(counts)
        all_pairs.extend(pairs)
        print("140",*counts,flush=True)
    save("sizes","n k classes comparisons predicted tied all_r permanent reverse square",totals)
    save("pairs","n x y abc lags g_k g_all roots_k roots_all reverse square",all_pairs)
    save("limits","a b c n lower denominator",limits())


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    main()
