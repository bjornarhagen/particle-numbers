"""216. Independently verify the rank, support and mixed comparisons."""
from collections import Counter
import csv
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
A = {0,1,5}
S = {i-j for i in A for j in A if i!=j}
POINTS = [(5,-4),(4,-5),(1,-5),(1,0),(0,1)]


def sizes():
    for p in range(5,30):
        if any(p%d==0 for d in range(2,p)):
            continue
        q = p
        while q<23:
            q *= p
        yield p,q


def table(name,header,rows):
    n = 0
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==header.split()
        for row,expected in zip(data,rows,strict=True):
            assert row==list(map(str,expected)),(name,row,expected)
            n += 1
    return n


def reduce_rows(p,rows):
    # Sparse elimination, normalized by leading index.
    pivots = {}
    for row in rows:
        r = dict(row)
        while r:
            i = min(r)
            u = r[i]%p
            if not u:
                del r[i]
            elif i in pivots:
                for j,x in pivots[i].items():
                    r[j] = (r.get(j,0)-u*x)%p
                    if not r[j]:
                        del r[j]
            else:
                pivots[i] = {j:x*pow(u,-1,p)%p for j,x in r.items()}
                break
    return pivots


def ranks():
    for p,m in sizes():
        for b in range(1,p):
            columns = []
            for i in A:
                columns.append({(j-i)%m:pow(b,j,p) for j in A})
                columns.append({(i-j)%m:pow(b,-j,p) for j in A})
            assert len(reduce_rows(p,columns))==5
            rows = [{} for _ in range(m)]
            for i in A:
                for j in A:
                    for k in A:
                        u,v = (j-i)%m,(i-k)%m
                        t = pow(b,j-k,p)
                        rows[u][v] = (rows[u].get(v,0)+t)%p
                        rows[v][u] = (rows[v].get(u,0)-t)%p
            for i,r in enumerate(rows):
                assert any(r.values())==(i in {j%m for j in S})
                assert not sum(x*pow(b,-j,p) for k,x in r.items()
                               for j in S if j%m==k)%p
            assert len(reduce_rows(p,rows))==4
            ratios = []
            for u,v in POINTS[:3]:
                r = sum(int(x+u in A and x-v in A)-
                        int(x-u in A and x+v in A) for x in A)
                ratios.append(rows[u%m][v%m]*pow(r,-1,p)%p)
            assert ratios==[pow(b,j,p) for j in (1,-1,-4)]
            assert (ratios[0]==ratios[1]==ratios[2])==(b==1)
            yield p,m,b,5,4,0,*ratios,int(b==1)


def equations(m,v):
    for j in range(m):
        if min(j,m-j) in {1,4,5}:
            continue
        i = next(i for i in reversed(range(3)) if v[i])
        a = (0,1,5)[i]
        for k,c in enumerate((0,1,5)):
            if c!=a:
                yield {(j+c)%m:v[i],(j+a)%m:-v[k]}


def columns():
    for p,m in sizes():
        for u in [1,0]:
            for w in (range(p) if u else [1,0]):
                for y in (range(p) if u or w else [1]):
                    v = (u,w,y)
                    r = reduce_rows(p,equations(m,v))
                    free = sorted(set(range(m))-r.keys())
                    assert len(free) in (1,2)
                    possible = set()
                    for l in free:
                        a = [int(j==l) for j in range(m)]
                        for i in sorted(r,reverse=True):
                            a[i] = -sum(a[j]*x for j,x in r[i].items())%p
                        possible.update(j for j,x in enumerate(a) if x)
                    if sum(bool(z) for z in v)==1:
                        target = [{0,6},{1,4},{m-4,5}][v.index(1)]
                        assert possible==target and len(free)==2
                    elif u==w==y:
                        assert len(possible)==m and len(free)==2
                    else:
                        assert possible=={a for a,x in zip((0,1,5),v) if x} and len(free)==1
                    yield p,m,*v,len(free),sum(2**i for i in possible)


def count(mask,m,h):
    # Rearrange h residues as m-bit columns. For each first site and
    # both signs, count triples by their offsets modulo the cofactor.
    cols = [0]*h
    for i,j in mask:
        cols[j] |= 1<<i
    bound = (1<<m)-1

    def turn(bits,x):
        k = x%m
        return ((bits>>k)|(bits<<(m-k)))&bound

    # Parity of the summed offsets equals parity of the sum of
    # the last two residues, regardless of the first one.
    copies = Counter((x,j%2) for j,x in enumerate(cols) if x)
    for u,v in POINTS:
        raw = signed = 0
        for (a,_),i in copies.items():
            for (b,r),j in copies.items():
                left = a&turn(b,u)
                right = a&turn(b,-u)
                for (c,s),k in copies.items():
                    n = ((left&turn(c,-v)).bit_count()-(right&turn(c,v)).bit_count())*i*j*k
                    raw += n
                    signed += (-1)**(r+s)*n
        yield u,v,raw,signed


def controls():
    for p,m in sizes():
        for a,pair in zip((0,1,5),({0,6},{1,4},{-4,5})):
            s = {x%m for x in S}
            allowed = [j for j in range(m) if all((j-b)%m in s for b in A-{a})]
            assert set(allowed)=={i%m for i in pair}
        assert [j for j in range(m) if (j-1)%m in s
                and ((j-5)%m in s or (j-6)%m in s)]==[0,2,5,6]
        for h in (2,2*(p+1 if p%3==1 else p-1)):
            assert h%3 and h%p and h%2==0
            original = {(j%m,j%h) for j in A}
            reverse = {(-i%m,-j%h) for i,j in original}
            all_slots = {(j%m,j%h) for j in range(m*h)}
            assert len(all_slots)==m*h
            if h==2:
                other = {(u,v) for u,v in all_slots if not v or u in A}
            else:
                other = original|{(u,v) for u,v in all_slots if v<=p+2 and v not in A}
            base = {}
            for name,data,sign in [("target",original,1),("mirror",reverse,-1),
                                   ("opposite",all_slots-original,-1),
                                   ("both",all_slots-reverse,1),("extra",other,1)]:
                c = Counter(i for i,j in data)
                offset = min(c[i] for i in range(m)) if name!="extra" else (1 if h==2 else p)
                reflected = name in ("mirror","both")
                complemented = name in ("opposite","both")
                for i in range(m):
                    mark = (-i%m if reflected else i) in A
                    assert c[i]==offset+int(mark!=complemented)
                for u,v,raw,z in count(data,m,h):
                    if name=="target":
                        base[u,v] = (raw,z)
                    n,r = base[u,v]
                    assert raw==sign*n
                    if name!="extra":
                        assert z==sign*r
                    elif (u,v)==((5,-4) if h==2 else (1,0)):
                        assert (z-r)%p
                    yield p,m,h,name,u,v,raw,z%p


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    n = table("ranks","p M alpha span rank coordinates scale1 scale2 scale3 uniform",ranks())
    j = table("columns","p M v0 v1 v5 dimension support",columns())
    k = table("controls","p M h label u v projected mixed",controls())
    if "--details" in sys.argv:
        print(f"{n} ranks, {j} possible lines, {k} projection controls")
    print("216 verified")
