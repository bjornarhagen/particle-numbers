"""222. Independent symmetric forms, inverse Pascal sums and sparse elimination."""
import csv
from collections import Counter, defaultdict
from itertools import combinations
from functools import cache
from math import comb
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
P = [7,11,13,17,19]
A = {0,1,5}
ZERO = (0,)*24


def table(name,fields,rows):
    path = HERE/(name+".csv")
    count = 0
    with path.open() as stream:
        reader = csv.reader(stream)
        assert next(reader)==fields.split()
        for row,data in zip(reader,rows,strict=True):
            assert row==[str(x) if x is not None else "" for x in data],(name,row,data)
            count += 1
    return count


@cache
def lucas(j):
    """x^j+y^j in the basis S^(j-2i) L^i, S=x+y, L=xy."""
    if j<2:
        return (2-j,)
    out = list(lucas(j-1))+[0]*(1-j%2)
    for i,x in enumerate(lucas(j-2)):
        out[i+1] -= x
    return tuple(out)


@cache
def form(p,d):
    # First Y(x)Y(y) by paired indices, multiplied by Y(−S/(1+L)).
    groups = [defaultdict(int) for _ in range(1+d//2)]
    for i in range(d//2+1):
        for j in range(i,d-i+1):
            v = lucas(j-i) if j!=i else (1,)
            for k in range(d-i-j,-1,-2):
                t = (d-i-j-k)//2
                if max(i,j,k)>=p or (k==0 and t):
                    continue
                r = (-1)**(k+t)*comb(k+t-1,t) if k else 1
                for b,w in enumerate(v):
                    groups[i+b+t][i,j,k] += r*w
    return tuple([(i,j,k,r%p) for (i,j,k),r in row.items() if r%p] for row in groups)


def signature(p,d,a):
    v = tuple(sum(c*a[i]*a[j]*a[k] for i,j,k,c in row if a[i] and a[j] and a[k])%p
                 for row in form(p,d))
    if d<=p:
        return v
    return tuple(sum(r*comb(d-2*k,i-k) for k,r in enumerate(v) if k<=i)%p
                 for i in range(d+1-p,d//2+1))


@cache
def zpow(e):
    if e<0:
        return tuple(w*(-1)**j for j,w in enumerate(zpow(-e)))
    if e==0:
        return (1,)+ZERO[1:]
    return tuple(sum(comb(e,j)*comb(e+n-j-1,n-j) for j in range(n+1)) for n in range(24))


def make(p,sign=1,scale=1,offset=0):
    a,b,c = (zpow((offset+sign*t)%(p*p)) for t in (-2,-1,3))
    return tuple(scale*(i+j+k)%p for i,j,k in zip(a,b,c))[:p-1]+ZERO[p-1:]


def canonical(p,sign,scale):
    shifts = [e for e in range(p) if make(p,sign,scale,e)[1]==0]
    assert len(shifts)==1
    return shifts[0]


@cache
def examples(p):
    answer = {}
    for scale in range(1,p):
        for sign in [1,-1]:
            if (scale**3-sign)%p:
                continue
            b = canonical(p,sign,scale)
            a = make(p,sign,scale,b)
            assert a[0] not in answer
            answer[a[0]] = a,sign,scale,b
    assert len(answer)==(6 if p%3==1 else 2)
    return answer


@cache
def wanted(p,d):
    return signature(p,d,make(p))


def powers(j):
    return tuple(v if i else v+(-1)**j for i,v in enumerate(lucas(j)))


@cache
def lookup(p,d,m,a):
    # Enumerate all possible assignments to the unknown pair.
    rows = defaultdict(list)
    if m:
        v = powers(d)
        w = (0,)+powers(d-3)
        odd = [m*m*x for x in v]
        even = [-m*a*(x+3*y) for x,y in zip(v,w,strict=True)]
    else:
        odd = [0]+[-a*a*x for x in powers(d-3)]
        even = [0]*len(odd)
    for x in (range(p) if not m or d!=p else [0]):
        for y in (range(p) if m else [0]):
            rows[tuple((x*u+y*v)%p for u,v in zip(odd,even))].append((x,y))
    return dict(rows)


def children(p,d,a):
    m = a[0]
    if d>p:
        for z in range(p if not m and d==p+2 else 1):
            u = list(a)
            if not m and d==p+2:
                u[p-3] = z
            if signature(p,d,u)==wanted(p,d):
                yield tuple(u)
        return
    table = lookup(p,d,m,a[3] if m else a[1])
    free = not m and d>=9 and d!=p+6
    for z in (range(p) if free else [0]):
        t = list(a)
        if free:
            t[d-5] = z
        residual = tuple((x-y)%p for x,y in zip(wanted(p,d),signature(p,d,t)))
        for x,y in table.get(residual,()):
            if m:
                t[d],t[d-3] = x,y
            else:
                t[d-2] = x
            yield tuple(t)


def weighted(answers):
    for p in P:
        states = {}
        for m in range(p):
            states[m] = []
            for x in range(p):
                row = [m]+list(ZERO[1:])
                row[3 if m else 1] = x
                if signature(p,3,row)==wanted(p,3):
                    states[m].append(tuple(row))
        for d in range(3,2*p-2,2):
            for m in range(p):
                if d>3:
                    states[m] = [t for row in states[m] for t in children(p,d,row)]
                live = set(states[m])
                assert len(live)==len(states[m])
                pred = {examples(p)[m][0]} if m in examples(p) else set()
                extra = missing = ""
                if d==2*p-3:
                    extra,missing = len(live-pred),len(pred-live)
                    assert not missing and (p<17 or not extra)
                yield p,m,d,len(live),len(pred),extra,missing
            assert sum(map(len,states.values()))<=100000
        answers[p] = sorted(row for group in states.values() for row in group)


def positions(p,y):
    # y(x)=sum_j w_j (1+2x/(1−x))^j.
    # Invert first the change of variable, then the Pascal moments.
    u = [y[0]]
    for i in range(1,p):
        t = y[i]-sum(u[k]*(1<<k)*comb(i-1,k-1) for k in range(1,i))
        u.append(t*pow(2,-i,p)%p)
    c = [0]*p
    for i in reversed(range(p)):
        c[i] = (u[i]-sum(c[k]*comb(k,i) for k in range(i+1,p)))%p
    return tuple(c)


def defects(p,c):
    # Distinct gaps record the signed differences. Equal gaps,
    # repeated indices and reversed orientation add no comparisons.
    out = Counter()
    for i,j,k in combinations(range(p),3):
        a,b,h = j-i,k-j,p+i-k
        if len({a,b,h})<3:
            continue
        weight = c[i]*c[j]*c[k]
        key = tuple(sorted((a,b,h)))
        out[key] += weight if (a-b)*(b-h)*(h-a)>0 else -weight
    return out


def profiles(p):
    ref = defects(p,[int(i in A) for i in range(p)])
    approved = set()
    for n in range(3,p-2):
        # Every nonconstant binary orbit is prime length. Center its
        # exponent sum at zero to choose the one representative.
        for mask in combinations(range(p),n):
            if sum(mask)%p==0:
                c = tuple(int(i in mask) for i in range(p))
                if defects(p,c)==ref:
                    approved.add(c)
    return approved


def controls(answers):
    for p in P:
        target = defects(p,[int(i in A) for i in range(p)])
        binary = set()
        for y in answers[p]:
            c = positions(p,y)
            assert all(y[d]==sum(c[j]*zpow(j)[d] for j in range(p))%p for d in range(p))
            t = defects(p,c)
            assert all((t[k]-target[k])%p==0 for k in t.keys()|target.keys())
            b = False
            for z in set(c):
                trial = tuple((i-z)%p for i in c)
                if set(trial)=={0,1}:
                    assert sum(i*x for i,x in enumerate(trial))%p==0
                    binary.add(trial)
                    b = True
            claim = y[0] in examples(p) and examples(p)[y[0]][0]==y
            yield p,y[0],".".join(map(str,y[:p])),".".join(map(str,c)),int(claim),int(t==target),int(b)
        assert len(binary)==2 and binary==profiles(p)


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


def equations(m,v):
    for j in range(m):
        if j in {d%m for d in (-5,-4,-1,1,4,5)}:
            continue
        i = next(i for i in reversed(range(3)) if v[i])
        a = (0,1,5)[i]
        for k,c in enumerate((0,1,5)):
            if c!=a:
                yield {(j+c)%m:v[i],(j+a)%m:-v[k]}


def supports():
    for p in P:
        m = p
        off = {(i-j)%m for i in A for j in A if i!=j}
        pairs = [{0,6},{1,4},{p-4,5}]
        f1 = all({j for j in range(p) if all((j-s)%m in off for s in A-{i})}==pair
                 for i,pair in zip(sorted(A),pairs))
        f2 = len(off|{0}|{j%p for j in (-9,-6,-3,3,6,9)})==13<p
        f3 = {j for j in range(m) if (j-1)%m in off
              and ((j-5)%m in off or (j-6)%m in off)}=={0,2,5,6}
        f4 = True
        for u,v in [(5,-4),(4,-5),(1,-5)]:
            contributions = []
            for i in A:
                for j in A:
                    for k in A:
                        if (j-i-u)%p==(i-k-v)%p==0:
                            contributions.append(j-k)
                        if (j-i-v)%p==(i-k-u)%p==0:
                            contributions.append(j-k)
            f4 &= contributions==[u+v]
        if p>=17:
            assert all((f1,f2,f3,f4))
        for u in [1,0]:
            for w in (range(p) if u else [1,0]):
                for y in (range(p) if u or w else [1]):
                    v = (u,w,y)
                    r = reduce_rows(p,equations(m,v))
                    free = sorted(set(range(m))-r.keys())
                    possible = set()
                    for l in free:
                        a = [int(j==l) for j in range(m)]
                        for i in sorted(r,reverse=True):
                            a[i] = -sum(a[j]*x for j,x in r[i].items())%p
                        possible.update(j for j,x in enumerate(a) if x)
                    if sum(bool(t) for t in v)==1:
                        match = len(free)==2 and possible==pairs[v.index(1)]
                    elif u==w==y:
                        match = len(free)==2 and len(possible)==p
                    else:
                        match = len(free)==1 and possible=={j for j,t in zip(sorted(A),v) if t}
                    assert p<17 or match
                    yield (p,*v,len(free),sum(1<<j for j in possible),
                           int(f1),int(f2),int(f3),int(f4),int(match))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    answers = {}
    n = table("weighted","p m D live predicted extra missing",weighted(answers))
    k = table("supports","p v0 v1 v5 dim mask f1 f2 f3 f4 match",supports())
    j = table("controls","p m expansion positions model signed binary",controls(answers))
    if "--details" in sys.argv:
        print(f"{n} weighted counts, {k} support tests, {j} final solutions")
    print("222 verified")
