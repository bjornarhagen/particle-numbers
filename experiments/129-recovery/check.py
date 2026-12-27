"""Reconstruct the cyclic words, correlation classes and equality closure."""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import combinations
from math import gcd
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def divide(x,y):
    # Low coefficient first. All divisors here are monic.
    z = list(x)
    result = [0]*max(0,len(x)-len(y)+1)
    for i in reversed(range(len(result))):
        result[i] = z[i+len(y)-1]
        for j,a in enumerate(y):
            z[i+j] -= a*result[i]
    return tuple(result),tuple(z[:len(y)-1])


@lru_cache(None)
def polynomial(d):
    # Primitive d-th roots, separating off all smaller orders.
    p = (-1,)+(0,)*(d-1)+(1,)
    for i in range(1,d):
        if d%i==0:
            p,r = divide(p,polynomial(i))
            assert not any(r)
    assert p[-1]==1
    return p


def holes(x):
    n = len(x)
    absent = {d for d in range(1,n+1) if n%d==0 and not any(divide(x,polynomial(d))[1])}
    return mask(i for i in range(n) if n//gcd(i,n) in absent)


def mask(items):
    return sum(1<<j for j in items)


def necklaces(n):
    # Generate representatives in lexicographic order by extending prefixes
    # that could still be the least cyclic rotation of their completion.
    a = [0]*(n+1)
    def extend(j,period):
        if j>n:
            if n%period==0:
                yield tuple(a[1:])
            return
        a[j] = a[j-period]
        yield from extend(j+1,period)
        if a[j-period]==0:
            a[j] = 1
            yield from extend(j+1,j)
    return extend(1,1)


def histogram(x,k):
    n = len(x)
    return tuple(sorted((x+x)[j:j+k] for j in range(n)))


def lag(x):
    a = x+x
    return tuple(sum(v*w for v,w in zip(x,a[k:])) for k in range(len(x)))


def signature(x):
    # Arbitrary triples at distinct offsets are characterized by the three
    # directed gaps up to cyclic order. Keep the pair data for repeated taps.
    n = len(x)
    values = []
    for a,b,c in combinations((i for i,v in enumerate(x) if v),3):
        p,q,r = b-a,c-b,n+a-c
        values.append(min((p,q,r),(q,r,p),(r,p,q)))
    return (lag(x),tuple(sorted(values)))


def pairs(count):
    return sum(k*(k-1)//2 for k in count.values())


def check_width(row,n):
    k = n-(n+2)//3
    assert (n,k)==(int(row["n"]),int(row["k"]))
    x,y = (tuple((int(row[j])>>i)&1 for i in range(n)) for j in ("X","Y"))
    assert y==(x[0],*reversed(x[1:])) and sum(x)==3
    a,b,c = [j for j,v in enumerate(x) if v]
    assert a==0 and c-b>b-a and n-c>c-b and c==k-1
    assert lag(x)==lag(y) and histogram(x,k-1)==histogram(y,k-1)
    assert histogram(x,k)!=histogram(y,k)
    names = "orbits below_ties below_lag_ties at_ties triple_ties min_holes".split()
    if n>18:
        assert not any(row[t] for t in names)
        return
    earlier,extra,full = Counter(),Counter(),Counter()
    corr = defaultdict(list)
    mass = 0
    for pattern in necklaces(n):
        mass += len(set(histogram(pattern,n)))
        short = histogram(pattern,k-1)
        earlier[short] += 1
        extra[short,lag(pattern)] += 1
        full[histogram(pattern,k)] += 1
        corr[signature(pattern)].append(pattern)
    assert mass==1<<n
    ties = 0
    fewest = None
    for words in corr.values():
        if len(words)>=2:
            ties += len(words)*(len(words)-1)//2
            missing, = set(map(holes,words))
            assert missing.bit_count()*3>=n
            fewest = min(fewest or n,missing.bit_count())
    values = (sum(full.values()),pairs(earlier),pairs(extra),pairs(full),ties,fewest)
    assert values[2]>0 and values[3]==0
    assert [row[z] for z in names]==["" if v is None else str(v) for v in values]


def supports(n):
    # Orbits under the unit permutations, without using the order partition.
    units = [i for i in range(n) if gcd(i,n)==1]
    blocks = set()
    for j in range(1,n):
        blocks.add(frozenset(u*j%n for u in units))
    blocks = list(blocks)
    for i in range(1<<len(blocks)):
        z = set().union(*(b for j,b in enumerate(blocks) if (i>>j)&1))
        if len(z)*3<n:
            yield z


def reach(n,missing):
    # Keep explicit undirected graphs and propagate every new connected pair.
    vertices = set(range(n))-missing
    edges = {}
    for t in missing:
        u = {x for x in vertices if (x+t)%n in vertices}
        edges[t] = {x:{(-x-t)%n}|{y for y in u if (x-y)%n in vertices} for x in u}
    change = True
    while change:
        change = False
        components = Counter()
        for t,graph in edges.items():
            unseen = set(graph)
            while unseen:
                block,stack = set(),[next(iter(unseen))]
                while stack:
                    x = stack.pop()
                    if x in block:
                        continue
                    block.add(x)
                    stack.extend(graph[x]-block)
                unseen -= block
                components[t] += 1
                for y in block:
                    for x in block:
                        s = (x-y)%n
                        p = (y+t)%n
                        if s in missing and p not in edges[s][y]:
                            edges[s][p].add(y)
                            edges[s][y].add(p)
                            change = True
    return {k for k,v in components.items() if v>1},sum(components.values())+len(vertices)


def support_audit():
    records = {}
    for r in rows("frequency"):
        key = int(r["n"]),int(r["missing"])
        assert key not in records
        records[key] = tuple(int(r[k]) for k in ("r","unresolved","classes"))
    tested = unresolved = 0
    for n in range(6,51):
        for missing in supports(n):
            bad,classes = reach(n,missing)
            assert (len(missing),mask(bad),classes)==records.pop((n,mask(missing)))
            expected = {t for t in range(n) if (t-2)%4==0 and n%4==0}
            if expected and expected<=missing:
                assert bad==expected
                # An explicit assignment of phase exponents modulo 3 on S.
                active = set(range(n))-missing
                phase = {u:(0,1,None,-1)[u%4] for u in active}
                for t in range(n):
                    ratios = {(phase[(u+t)%n]-phase[u])%3 for u in active if (u+t)%n in active}
                    if t in active:
                        assert ratios=={phase[t]%3}
                    assert (len(ratios)>1)==(t in bad)
                unresolved += 1
            else:
                assert not bad
            tested += 1
    assert not records
    return tested,unresolved


def controls():
    def triple(z):
        n = len(z)
        return Counter({(i,j):sum(v*z[(i+k)%n]*z[(j+k)%n] for k,v in enumerate(z))
                        for i in range(n) for j in range(n)})
    for kind,r in zip(("binary","weighted"),rows("controls"),strict=True):
        assert r["kind"]==kind
        n = int(r["n"])
        a,b = (tuple(map(int,r[s].split())) for s in ("X","Y"))
        assert len(a)==len(b)==n and b not in histogram(a,n)
        if kind=="binary":
            assert set(a)==set(b)=={0,1}
            assert (mask(i for i,v in enumerate(a) if v),mask(i for i,v in enumerate(b) if v))==(315,441)
            assert holes(a)==mask(range(2,n,2))
        else:
            assert a==(10,6,5,6,0,6,5,6) and b==(8,6,9,6,2,6,1,6)
            assert holes(a)==(1<<2)+(1<<6)
        assert holes(a)==holes(b)==int(r["missing"])
        assert lag(a)==lag(b) and triple(a)==triple(b) and histogram(a,2*n//3)!=histogram(b,2*n//3)
        assert (r["lag_tie"],r["triple_tie"],r["width_tie"])==("1","1","0")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions by running without -O.")
    for n,row in zip((*range(6,19),19,23,27,31,64,97,137),rows("widths"),strict=True):
        check_width(row,n)
        if "--details" in sys.argv and n<=18:
            print(n,*(row[k] for k in ("orbits","below_ties","below_lag_ties","triple_ties","min_holes")))
    controls()
    total,left = support_audit()
    print("129  Verified thirteen complete sizes, two controls and",total,
          "dense supports including",left,"with residual phase ambiguity")
