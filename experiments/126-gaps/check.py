"""Verify the six-symbol cases by walks and the finite rings by binary windows."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal as D, localcontext
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE/(name+".csv")).open() as source:
        yield from csv.DictReader(source)


def patterns(prefix="0"):
    if len(prefix)==6:
        yield prefix
    else:
        for i in range(int(max(prefix))+2):
            yield from patterns(prefix+str(i))


def shifts(x):
    return [(x+x)[i:i+len(x)] for i in range(len(x))]


def walks(x):
    edges = Counter(y[:2] for y in shifts(x))
    def extend(word):
        if len(word)==6:
            if edges[word[-1]+word[0]]:
                yield word
            return
        for edge,count in edges.items():
            if count and edge[0]==word[-1]:
                edges[edge] -= 1
                yield from extend(word+edge[-1])
                edges[edge] += 1
    yield from extend(x[:1])


def canonical(a,b):
    # Rename by first occurrence, allowing joint renaming of both lists.
    def names(x,y):
        table = {}
        return tuple(table.setdefault(c,len(table)) for c in x+y)
    return min(names(i,j) for x,y in ((a,b),(b,a)) for i in shifts(x) for j in shifts(y))


def verify_classes():
    expected = set()
    words = list(patterns())
    assert len(words)==203
    for x in words:
        for y in walks(x):
            if y not in shifts(x):
                expected.add(canonical(x,y))
    assert len(expected)==11
    for j,r in zip(range(1,12),rows("classes"),strict=True):
        a,b = r["X"],r["Y"]
        expected.remove(canonical(a,b))
        assert j==int(r["row"]) and len(a)==len(b)==6
        assert int(r["mirror"])==int(a[::-1] in shifts(b))
        for k in range(1,7):
            count = Counter(t[:k] for t in shifts(a))
            count.subtract(t[:k] for t in shifts(b))
            if any(count.values()):
                assert k==(4 if j==11 else 3)
                assert Counter(r["left"].split())==+count and Counter(r["right"].split())==-count
                break
        else:
            raise AssertionError("Equal orders")
        letters = sorted(set(a))
        orders = set()
        for repl in permutations(letters):
            table = dict(zip(letters,repl))
            left,right = ("".join(map(table.get,x)) for x in (a,b))
            mult = [left.count(c) for c in letters]
            if mult==sorted(mult,reverse=True):
                orders.add(tuple(sorted((min(shifts(left)),min(shifts(right))))))
        assert int(r["copies"])==len(orders)
    assert not expected


def words(x,n):
    ring = x+(x<<n)
    return [(ring>>i)&((1<<n)-1) for i in range(n)]


def necklace(x,n):
    return min(words(x,n))


def reflect(x,n):
    return int(f"{x:0{n}b}"[::-1],2)


def mask(gaps):
    x = 1
    pos = 0
    for h in gaps[:-1]:
        pos += h
        x |= 1<<pos
    return x


def lags(x,n):
    return tuple((x&u).bit_count() for u in words(x,n))


def long_pairs(n):
    result = {}
    def add(x,h):
        if h>n//2:
            pair = tuple(sorted((necklace(x,n),necklace(reflect(x,n),n))))
            assert pair not in result and pair[0]!=pair[1]
            result[pair] = h
    for small,big in combinations(range(1,n),2):
        if 3*(small+big)==n:
            add(mask((small,small,big,small,big,big)),3*small+big)
    for a,b,c in combinations(range(1,n),3):
        z,r = divmod(n-a-b-c,3)
        if z>0 and not r and z not in (a,b,c):
            add(mask((a,z,b,z,c,z)),a+z+b)
    return result


def separates(group,reverse):
    return len(group)>2 or (len(group)==2 and reverse[group[0]]!=group[1])


def audit_size(n,r):
    inputs = {}
    for places in combinations(range(1,n),5):
        x = 1+sum(1<<i for i in places)
        doubled = x+(x<<n)
        if all((doubled>>i)%(1<<n)>=x for i in places):
            inputs[x] = words(x,n)
    assert sum(len(set(w)) for w in inputs.values())==comb(n,6)
    assert len(inputs)==int(r["orbits"])
    reverse = {x:necklace(reflect(x,n),n) for x in inputs}
    lag = {x:lags(x,n) for x in inputs}
    remaining = list(inputs)
    other = equal = None
    long = {}
    for k in range(n+1):
        width = (1<<k)-1
        bins = defaultdict(list)
        for x in remaining:
            bins[tuple(sorted(w&width for w in inputs[x]))].append(x)
        remaining = []
        tied = 0
        for group in bins.values():
            if len(group)<2:
                continue
            remaining.extend(group)
            tied += comb(len(group),2)
            if k>=n//2:
                assert not separates(group,reverse)
                if k>n//2:
                    long[tuple(sorted(group))] = k
            if separates(group,reverse):
                other = k
                sub = defaultdict(list)
                for x in group:
                    sub[lag[x]].append(x)
                if any(separates(part,reverse) for part in sub.values()):
                    equal = k
        if k==n//2:
            assert tied==int(r["half"])
        if not remaining:
            break
        last,number = k,tied
    assert last==int(r["last"])==2*n//3-2+(n%6==3)
    assert number==int(r["ties"])
    assert long==long_pairs(n) and len(long)==int(r["past"])
    assert int(r["nonmirror"])==other and other<n//2
    assert r["lag_nonmirror"]==("" if equal is None else str(equal))
    if n%3==0:
        assert other==equal==n//2-1
    if n==27:
        assert number==1


def memory(x,n,k):
    # One integer update per slot. Drop the bit that just left the window.
    y = total = 0
    for i in range(1-k,n):
        y = (y>>1)+(((x>>(i%n))&1)<<(k-1))
        if i>=0:
            total += y**3
    return total


def taps(x,n,w):
    # Count complete words at the target width, then sum their interior bits.
    u = Counter(j%(1<<(w+1)) for j in words(x,n))
    return Counter({i:sum(c for z,c in u.items() if z&1 and (z>>w) and z&(1<<i))
                    for i in range(1,w)})


def audit_probe(n,tag,r):
    x,y = (tuple(map(int,r[k].split())) for k in ("X","Y"))
    assert all(len(z)==6 and min(z)>0 and sum(z)==n for z in (x,y))
    a,b = mask(x),mask(y)
    assert necklace(a,n)!=necklace(b,n) and lags(a,n)==lags(b,n)
    mirror = necklace(reflect(a,n),n)==necklace(b,n)
    assert mirror==(tag in ("row10","row11"))
    w = int(r["last"])
    for k in (w,w+1):
        u,v = (Counter(t%(1<<k) for t in words(z,n)) for z in (a,b))
        assert (u==v)==(k==w)
    diff = taps(a,n,w)
    diff.subtract(taps(b,n,w))
    listed = {int(i):int(j) for t in r["triple"].split() for i,j in [t.split(":")]}
    assert listed=={i:v for i,v in diff.items() if v}
    if tag=="row10":
        p,q,z = x[1::2]
        assert p<q<z and x[::2]==(1,1,1) and w==1+p+q==2*n//3-2
        predicted = Counter((p,p+1))
        predicted.subtract((q,q+1))
        assert diff==predicted
    elif tag=="row11":
        p,q = x[0],x[2]
        assert p<q and w==3*p+q==2*n//3-2+(n%6==3)
        assert diff==Counter({p+q:1,2*p:-1})
    else:
        assert w==n//2-1
    u,v = (memory(z,n,w+1) for z in (a,b))
    assert u-v==int(r["cube"])==6*sum(c*2**(w+j) for j,c in diff.items())
    full = (1<<n)-1
    assert memory(full^a,n,w+1)-memory(full^b,n,w+1)==v-u
    folded = u-v+memory(reflect(a,n),n,w+1)-memory(reflect(b,n),n,w+1)
    assert folded==int(r["folded"])
    if mirror:
        assert not folded and u!=v and not sum(diff.values())


def maximize(f):
    # Ternary search independent of the derivative and hyperbolic formula.
    a,b = D(0),D(1)
    for _ in range(175):
        lo,hi = (2*a+b)/3,(a+2*b)/3
        if f(lo)>f(hi):
            b = hi
        else:
            a = lo
    return (a+b)/2


def tuning(records,detail):
    with localcontext() as ctx:
        ctx.prec = 80
        low,high = D(1),D(5)
        for _ in range(230):
            c = (low+high)/2
            u = (2*c/3).exp()
            if 4*(u-1)/(u+1)>c:
                low = c
            else:
                high = c
        sinh = ((c/3).exp()-(-c/3).exp())/2
        limits = (-D(1)).exp(),c,3*c**4/(4*sinh**3)
        if detail:
            print("Limits",*map(float,limits))
        for n in (15,21,27,33,63,123,243,483,963):
            r = records.pop((n,"tune"))
            def raw(x):
                return 6*(x**(n-2)-x**(n-1))
            def normalized(x):
                total = D(1)
                for _ in range(2*n//3-1):
                    total = 1+x*total
                return raw(x)/(n*total**3)
            a,b = maximize(raw),maximize(normalized)
            v = normalized(b)
            values = a,a**(n-2),b,-n*b.ln(),v,v*n**5
            fields = "raw_retention attenuation retention ns gap scaled".split()
            assert all(abs(D(r[key])/x-1)<D("1e-18") for key,x in zip(fields,values,strict=True))
            assert a>b and normalized(a)<v and raw(a)>raw(b)
            errors = [abs(x/y-1) for x,y in zip(values[1::2],limits,strict=True)]
            if n==963:
                assert max(errors)<D(".001")
            if detail:
                print("Retention",n,*map(float,values))


def verify(detail=False):
    verify_classes()
    records = {}
    for r in rows("sizes"):
        key = int(r["n"]),r["test"]
        assert key not in records
        records[key] = r
    for n in range(12,31):
        r = records.pop((n,"all"))
        audit_size(n,r)
        if detail:
            print("All",n,*(r[k] for k in "orbits last ties half past nonmirror lag_nonmirror".split()))
    examples = 0
    for n in (*range(12,31),31,37,41,53,61,97,137,271,1000):
        tags = ["row10"]
        if n%3==0:
            tags += ["row11","row8" if n%6==0 else "row9"]
        if n==27:
            tags.append("other")
        for tag in tags:
            audit_probe(n,tag,records.pop((n,tag)))
            examples += 1
    tuning(records,detail)
    assert not records
    print(f"126  Verified all eleven symbolic classes, nineteen complete sizes, "
          f"{examples} examples and nine retention comparisons.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation.")
    verify("--details" in sys.argv)
