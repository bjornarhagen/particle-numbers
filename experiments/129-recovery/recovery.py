"""Challenge the sharp width argument. Use python run.py 129."""
from collections import Counter, defaultdict
import csv
from itertools import combinations, permutations
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent
WIDTH = "n k X Y orbits below_ties below_lag_ties at_ties triple_ties min_holes"
FREQ = "n missing r unresolved classes"
CONTROL = "kind n X Y missing lag_tie triple_tie width_tie"
LARGE = (19,23,27,31,64,97,137)


def periodic(bits,n):
    z = bits+(bits<<n)
    mask = (1<<n)-1
    return [(z>>j)&mask for j in range(n)]


def cycles(n):
    """Prefer the smallest integer rotation, including the all-zero word."""
    yield [0]*n
    for a in range(1,1<<n,2):
        ring = periodic(a,n)
        if a==min(ring):
            yield ring


def hist(ring,k):
    return tuple(sorted(u&((1<<k)-1) for u in ring))


def bits(word,n):
    return tuple((word>>j)&1 for j in range(n))


def missing(x):
    # Total Fourier power on modes of exact order d. The rational input
    # forces either all or none of the modes of each order to vanish.
    n = len(x)
    power = {}
    for d in range(1,n+1):
        if n%d==0:
            energy = d*sum(sum(x[i::d])**2 for i in range(d))
            power[d] = energy-sum(e for k,e in power.items() if d%k==0)
            assert power[d]>=0
    return sum(1<<i for i in range(n) if not power[n//gcd(i,n)])


def collisions(groups):
    return sum(v*(v-1)//2 for v in groups.values())


def test_width(n):
    p,b = divmod(n,3)
    k = 2*n//3
    middle = p+int(b==2)
    marks = (0,p-1,p-1+middle)
    X = sum(1<<j for j in marks)
    Y = sum(1<<((-j)%n) for j in marks)
    x,y = periodic(X,n),periodic(Y,n)
    assert min(x)!=min(y) and hist(x,k-1)==hist(y,k-1) and hist(x,k)!=hist(y,k)
    def lags(w):
        return tuple((w[0]&v).bit_count() for v in w)
    assert lags(x)==lags(y)
    if n in LARGE:
        return (n,k,X,Y,*("",)*6)
    earlier,paired,exact = Counter(),Counter(),Counter()
    triples = defaultdict(list)
    for ring in cycles(n):
        a = ring[0]
        short = hist(ring,k-1)
        dist = lags(ring)
        earlier[short] += 1
        paired[short,dist] += 1
        exact[hist(ring,k)] += 1
        triples[dist,bytes((a&u&v).bit_count() for u,v in combinations(ring[1:],2))].append(a)
    least = n+1
    tied = 0
    for group in triples.values():
        if len(group)>1:
            tied += len(group)*(len(group)-1)//2
            zeros, = {missing(bits(a,n)) for a in group}
            least = min(least,zeros.bit_count())
    assert collisions(exact)==0 and collisions(paired)>0 and least*3>=n
    return (n,k,X,Y,sum(earlier.values()),collisions(earlier),collisions(paired),
            collisions(exact),tied,least if tied else "")


def hole_sets(n):
    by_order = defaultdict(set)
    for i in range(1,n):
        by_order[n//gcd(n,i)].add(i)
    options = [set()]
    for additional in by_order.values():
        options += [prev|additional for prev in options if 3*(len(prev)+len(additional))<n]
    return options


def closure(n,holes):
    # Union-find on the vertices of each missing shift. Other shifts
    # already have constant ratios, so no structure is needed for them.
    active = set(range(n))-holes
    maps = {t:{u:u for u in active if (u+t)%n in active} for t in holes}

    def leader(t,u):
        ids = maps[t]
        while ids[u]!=u:
            ids[u] = ids[ids[u]]
            u = ids[u]
        return u

    def merge(t,u,v):
        i,j = leader(t,u),leader(t,v)
        if i==j:
            return False
        maps[t][i] = j
        return True

    pending = []
    for t,ids in maps.items():
        for u in ids:
            merge(t,u,(-u-t)%n)
        for u,v in permutations(ids,2):
            s = (u-v)%n
            if s not in holes:
                merge(t,u,v)
            else:
                pending.append((t,u,v,s,(v+t)%n))
    change = True
    while change:
        change = False
        todo = []
        for t,u,v,s,w in pending:
            if leader(t,u)==leader(t,v):
                change |= merge(s,v,w)
            elif leader(s,v)==leader(s,w):
                change |= merge(t,u,v)
            else:
                todo.append((t,u,v,s,w))
        pending = todo
    sizes = {t:len({leader(t,u) for u in ids}) for t,ids in maps.items()}
    unresolved = {t for t,size in sizes.items() if size>1}
    return unresolved, len(active)+sum(sizes.values())


def frequency(n):
    for holes in hole_sets(n):
        out,count = closure(n,holes)
        exception = set(range(2,n,4)) if n%4==0 else set()
        assert out==(exception if exception<=holes else set())
        yield n,sum(1<<v for v in holes),len(holes),sum(1<<v for v in out),count


def control(label,x,y):
    n = len(x)
    def tuples(a,r):
        return Counter((a+a)[i:i+r] for i in range(n))
    def correlations(a):
        return tuple(sum(a[j]*a[(j+p)%n]*a[(j+q)%n] for j in range(n))
                     for p in range(n) for q in range(n))
    def lags(a):
        return tuple(sum(a[j]*a[(j+p)%n] for j in range(n)) for p in range(n))
    hole = missing(x)
    assert hole==missing(y) and lags(x)==lags(y) and correlations(x)==correlations(y)
    assert y not in tuples(x,n)
    assert tuples(x,2*n//3)!=tuples(y,2*n//3)
    assert (3*hole.bit_count()<n)==(label=="weighted")
    return label,n," ".join(map(str,x))," ".join(map(str,y)),hole,1,1,0


def save(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            assert len(row)==len(header.split())
            writer.writerow(row)


def main():
    save("widths",WIDTH,(test_width(n) for n in (*range(6,19),*LARGE)))
    save("frequency",FREQ,(row for n in range(6,51) for row in frequency(n)))
    save("controls",CONTROL,(
        control("binary",bits(315,12),bits(441,12)),
        control("weighted",(10,6,5,6,0,6,5,6),(8,6,9,6,2,6,1,6))))


if __name__=="__main__":
    main()
