"""222. Truncate the coefficient solver of 211 at x^p=y^p=0, then test 216."""
import csv
from collections import defaultdict
from functools import cache
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
PRIMES = (7,11,13,17,19)
A = (0,1,5)
S = {a-b for a in A for b in A if a!=b}
N = 24
WIDTH = 32
MASK = (1<<WIDTH)-1


def save(name,cols,rows):
    with (HERE/(name+".csv")).open("w",newline="") as out:
        w = csv.writer(out,lineterminator="\n")
        w.writerow(cols.split())
        w.writerows(rows)


@cache
def basis(d):
    """[degree d] Y(x) Y(y) Y(r), evaluated at x=1 and symbolic y."""
    co = defaultdict(lambda:[0]*(d+1))
    for i in range(d+1):
        for j in range(d-i+1):
            for s in range((d-i-j)//2+1):
                k = d-i-j-2*s
                if not k and s:
                    continue
                # r^k = (−1)^k (x+y)^k (1+xy)^−k
                v = co[tuple(sorted((i,j,k)))]
                factor = (-1)**(k+s)*(comb(k+s-1,s) if k else 1)
                for t in range(k+1):
                    v[j+s+t] += factor*comb(k,t)
    return co


@cache
def form(p,d):
    # Pack coefficient vectors for fast evaluation. Inputs and reduced
    # coefficients lie in [0,18], at most 24^3 triples. No carry is possible.
    assert N**3*(p-1)**4 < 1<<WIDTH
    return [(i,j,k,sum((a%p)<<(t*WIDTH) for t,a in enumerate(v)))
            for (i,j,k),v in basis(d).items() if k<p and any(a%p for a in v)]


def evaluate(p,d,a):
    packed = sum(t*a[i]*a[j]*a[k] for i,j,k,t in form(p,d) if a[i] and a[j] and a[k])
    return tuple(((packed>>(i*WIDTH))&MASK)%p for i in range(max(0,d+1-p),min(p,d+1)))


@cache
def power(e):
    if not e:
        return (1,)+(0,)*(N-1)
    if e<0:
        return tuple(x*(-1)**j for j,x in enumerate(power(-e)))
    # Multiply by (1+x)/(1−x).
    a = power(e-1)
    out = [1]
    for i in range(1,N):
        out.append(a[i]+a[i-1]+out[-1])
    return tuple(out)


def example(p,s=1,l=1,b=0):
    return tuple(sum(t)*l%p for t in zip(*(power(s*i+b) for i in (-2,-1,3))))


def expected(p):
    return {example(p,s,l)[:p-1]+(0,)*(N-p+1) for s in (-1,1) for l in range(1,p)
            if (s*l**3-1)%p==0}


@cache
def target(p,d):
    return evaluate(p,d,example(p))


def obstruction(p,d,a):
    return tuple((r-s)%p for r,s in zip(target(p,d),evaluate(p,d,a)))


@cache
def pivots(p,m,d):
    # Each column can be evaluated at the shortest possible prefix.
    a = [0]*N
    a[0] = m
    if m:
        a[3] = 216*pow(m*m,-1,p)%p
        ids = (d-3,d) if d!=p else (d-3,)
    else:
        a[1] = 1
        ids = (d-2,)
    ref = evaluate(p,d,a)
    cols = []
    for i in ids:
        a[i] = 1
        cols.append(tuple((x-y)%p for x,y in zip(evaluate(p,d,a),ref)))
        a[i] = 0
    if len(ids)==1:
        i = next((i for i,b in enumerate(cols[0]) if b),None)
        if i is None:
            return ids,cols,None
        return ids,cols,(i,pow(cols[0][i],-1,p))
    a,b = cols
    for i in range(d+1):
        for j in range(i+1,d+1):
            det = (a[i]*b[j]-a[j]*b[i])%p
            if det:
                return ids,cols,(i,j,pow(det,-1,p))
    return ids,cols,None


def solve(p,cols,pivot,r):
    if len(cols)==1:
        if not pivot:
            if not any(r):
                yield from ((x,) for x in range(p))
            return
        i,inv = pivot
        x = r[i]*inv%p
        if all(x*b%p==z for b,z in zip(cols[0],r)):
            yield x,
        return
    a,b = cols
    if pivot:
        i,j,inv = pivot
        x = (r[i]*b[j]-r[j]*b[i])*inv%p
        y = (r[j]*a[i]-r[i]*a[j])*inv%p
        if all((x*u+y*v)%p==z for u,v,z in zip(a,b,r)):
            yield x,y
        return
    # Rank at most one.
    i = next((i for i,k in enumerate(b) if k),None)
    for x in range(p):
        options = range(p) if i is None else ((r[i]-x*a[i])*pow(b[i],-1,p)%p,)
        for y in options:
            if all((x*u+y*v)%p==z for u,v,z in zip(a,b,r)):
                yield x,y


def start(p,m):
    if m:
        yield (m,0,0,216*pow(m*m,-1,p)%p)+(0,)*(N-4)
    else:
        for j in range(1,p):
            if j**3%p==648%p:
                yield (0,j)+(0,)*(N-2)


def extend(p,d,a):
    m = a[0]
    if d>p:
        # Last possible zero-count coefficient, then mixed terms alone.
        for j in (range(p) if not m and d==p+2 else [a[p-3]]):
            test = a[:p-3]+(j,)+a[p-2:]
            if not any(obstruction(p,d,test)):
                yield test
        return
    ids,cols,pivot = pivots(p,m,d)
    choices = range(p) if not m and d>=9 and d-5!=p+1 else (None,)
    for v in choices:
        prefix = list(a)
        if v is not None:
            prefix[d-5] = v
        r = obstruction(p,d,prefix)
        if not m:
            r = tuple(t*pow(a[1]**2,-1,p)%p for t in r)
        for sol in solve(p,cols,pivot,r):
            for i,w in zip(ids,sol):
                prefix[i] = w
            yield tuple(prefix)


def weighted(answers):
    for p in PRIMES:
        examples = expected(p)
        live = [a for m in range(p) for a in start(p,m)]
        for d in range(3,2*p-1,2):
            if d>3:
                prev,live = live,[]
                for a in prev:
                    live.extend(extend(p,d,a))
                    if len(live)>100000:
                        raise RuntimeError(f"unresolved at {p=}, {d=}")
            assert len(live)==len(set(live))
            for m in range(p):
                got = {a for a in live if a[0]==m}
                want = {a for a in examples if a[0]==m}
                extra = missing = ""
                if d==2*p-3:
                    extra = len(got-want)
                    missing = len(want-got)
                yield p,m,d,len(got),len(want),extra,missing
        answers[p] = live


def convert(p,a):
    # x=(z−1)/(z+1), (z+1)^p = 2, modulo z^p−1.
    k = [comb(p-1,i)*pow(2,-1,p)%p for i in range(p)]
    x = [(k[i-1]-k[i])%p for i in range(p)]
    c = [0]*p
    for j in reversed(range(p)):
        c = [sum(x[i]*c[t-i] for i in range(p))%p for t in range(p)]
        c[0] = (c[0]+a[j])%p
    return tuple(c)


def difference(c):
    p = len(c)
    return tuple(sum(x*(c[(i+j)%p]*c[(i+k)%p]-c[i-j]*c[i-k]) for i,x in enumerate(c))
                 for j in range(p) for k in range(p))


def signed_masks(p):
    # Order offset pairs to challenge the support first.
    target = difference([int(i in A) for i in range(p)])
    check = sorted(((j,k,target[p*j+k]) for j in range(1,p) for k in range(j+1,p)),
                   key=lambda r:-abs(r[2]))
    hi = (1<<p)-1
    for w in range(1<<p):
        def rot(j):
            return (w>>j)|((w<<(p-j))&hi)
        for j,k,b in check:
            if (w&rot(j)&rot(k)).bit_count()-(w&rot(p-j)&rot(p-k)).bit_count()!=b:
                break
        else:
            yield min(rot(j) for j in range(p))


def controls(answers):
    for p in PRIMES:
        bins = set(signed_masks(p))
        target = difference([int(i in A) for i in range(p)])
        present = set()
        for a in sorted(answers[p]):
            c = convert(p,a)
            t = difference(c)
            assert all((x-y)%p==0 for x,y in zip(t,target))
            binary = False
            for shift in range(p):
                b = tuple((x+shift)%p for x in c)
                if max(b)<=1:
                    binary = True
                    present.add(min(sum(x<<(i-j)%p for i,x in enumerate(b)) for j in range(p)))
            yield p,a[0],".".join(map(str,a[:p])),".".join(map(str,c)),int(a in expected(p)),int(t==target),int(binary)
        assert present==bins


def spaces(p):
    for x in range(p):
        for y in range(p):
            yield (1,x,y)
    for y in range(p):
        yield (0,1,y)
    yield (0,0,1)


def support(p,m,v):
    # Edges propagate nonzero ratios. A forced zero or a cycle whose
    # ratios fail to multiply to 1 kills a whole connected component.
    edges = [[] for _ in range(m)]
    zero = set()
    root = A[v.index(1)]
    outside = set(range(m))-{j%m for j in S}
    for j in outside:
        source = (j+root)%m
        for a,b in zip(A,v):
            dest = (j+a)%m
            if b==0:
                zero.add(dest)
            elif a!=root:
                edges[source].append((dest,b))
                edges[dest].append((source,pow(b,-1,p)))
    free = 0
    occupied = 0
    unseen = set(range(m))
    while unseen:
        start = unseen.pop()
        queue = [start]
        values = {start:1}
        ok = True
        for x in queue:
            if x in zero:
                ok = False
            for y,b in edges[x]:
                k = b*values[x]%p
                if y not in values:
                    values[y] = k
                    queue.append(y)
                    unseen.remove(y)
                elif values[y]!=k:
                    ok = False
        if ok:
            free += 1
            occupied += sum(1<<j for j in values)
    return free,occupied


def supports():
    for p in PRIMES:
        def translate(b,d=0):
            return {(j+d)%p for j in b}
        pairs = [(0,6),(1,4),(-4,5)]
        f1 = all(set.intersection(*(translate(S,a) for a in A if a!=j))==translate(pair)
                 for j,pair in zip(A,pairs))
        f2 = p>13 and len(translate(S|{0,-3,3,-6,6,-9,9}))==13
        b = translate(S,5)
        f3 = (b|translate(b,1))&translate(b,-4)==translate((0,2,5,6))
        delta = difference([int(i in A) for i in range(p)])
        f4 = True
        for u,v in [(5,-4),(4,-5),(1,-5)]:
            r = delta[(u%p)*p+(-v%p)]
            s = sum(int(i+u in A and i-v in A)-int(i-u in A and i+v in A) for i in A)
            f4 &= r==s!=0 and len(translate(S))==6
        for v in spaces(p):
            d,mask = support(p,p,v)
            if sum(x!=0 for x in v)==1:
                target = (2,sum(1<<(j%p) for j in pairs[v.index(1)]))
            elif v==(1,1,1):
                target = (2,(1<<p)-1)
            else:
                target = (1,sum(1<<j for j,x in zip(A,v) if x))
            yield (p,*v,d,mask,int(f1),int(f2),int(f3),int(f4),int((d,mask)==target))


if __name__=="__main__":
    answers = {}
    save("weighted","p m D live predicted extra missing",weighted(answers))
    save("supports","p v0 v1 v5 dim mask f1 f2 f3 f4 match",supports())
    save("controls","p m expansion positions model signed binary",controls(answers))
