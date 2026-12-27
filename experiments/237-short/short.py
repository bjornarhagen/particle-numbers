"""237. Find small literal witnesses for the exclusions of 233."""
import csv
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd
from pathlib import Path


ROOT = Path(__file__).resolve().parent
KEYS = "k C5 C6 U6 C7 S7 U7 C8 S8 U8 C9 S9 U9".split()
GAPS = range(11,19)
LINKS = list(product(GAPS,(-1,1),(-1,1)))
PAIRS = [(s,t) for s in range(1,11) for t in range(1,s+1)]
WEIGHTS = [s*s*t for s,t in PAIRS]
SIZE = len(KEYS)


def source(name):
    path = ROOT/f"{name}.csv"
    if not path.exists():
        path = ROOT.parent/"233-minimum"/path.name
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def save(name,header,rows):
    with (ROOT/f"{name}.csv").open("w",newline="") as f:
        out = csv.writer(f,lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


def coordinates(record):
    return tuple(int(record[key]) for key in KEYS)


RAW = {(int(r["s"]),int(r["t"])):coordinates(r) for r in source("readings")}
W = RAW[0,0]
UNITS = [tuple(int(i==j) for j in range(SIZE)) for i in range(SIZE)]


def dot(u,v):
    return sum(map(int.__mul__,u,v))


def sub(u,v,a):
    return tuple(x-a*y for x,y in zip(u,v,strict=True))


def reduce_by(x,y):
    # Descent in squared length. Only take strict improvements.
    proj = dot(x,y)
    norm = dot(y,y)
    if 2*abs(proj)>norm:
        return sub(x,y,(2*proj+norm)//(2*norm))
    return x


def small_columns(cols):
    # The objective here is just to find some shorter vectors.
    for _ in range(30):
        cols.sort(key=lambda x:dot(x,x))
        old = cols.copy()
        for j,x in enumerate(cols):
            for i in range(j):
                x = reduce_by(x,cols[i])
            cols[j] = x
        if old==cols:
            break
    return cols


@lru_cache(2000)
def free(rows):
    """Integer directions preserving the readings indexed by rows."""
    if not rows:
        return tuple(UNITS)
    cols = list(free(rows[:-1]))
    coeff = [dot(RAW[rows[-1]],c) for c in cols]
    while any(coeff):
        j = min((i for i,x in enumerate(coeff) if x),key=lambda i:abs(coeff[i]))
        a = coeff[j]
        if sum(bool(v) for v in coeff)==1:
            cols.pop(j)
            break
        for i,b in enumerate(coeff):
            if i!=j and b:
                q = (2*b+a)//(2*a)
                if q:
                    coeff[i] -= q*a
                    cols[i] = sub(cols[i],cols[j],q)
    return tuple(cols)


def alternatives(d,missed):
    basis = small_columns(list(free(missed)))
    tests = [d,*basis]
    for seq in (basis,list(reversed(basis))):
        x = d
        for _ in range(30):
            prev = x
            for direction in seq:
                x = reduce_by(x,direction)
            if prev==x:
                break
        tests.append(x)
    seen = set()
    for x in tests:
        if dot(x,W):
            g = gcd(*x)
            v = tuple(a//g for a in x)
            if v not in seen:
                seen.add(v)
                yield v


def margins(d,variation=0):
    """All lifts have zero net length and balance of signs.

    Use spare parameters to move mass between the three unconstrained
    gaps, and to exchange the four sign counts at a fixed spacing.
    """
    k,c5,c6,u6,c7,s7,u7,c8,s8,u8,c9,s9,u9 = d
    Z = [int(variation==g) for g in GAPS]
    G = [c5,c6-k,c7-s7,c8-s8,c9-s9+Z[0]]
    H = [s7-u7,s8-u8,s9-2*c5+s7-u9-Z[0]]
    R = [u7,u8,u9-Z[0]]
    H += [int(variation==g+10) for g in range(14,18)]
    R += [int(variation==g+20) for g in range(14,18)]
    H.append(u6-sum(H))
    R.append(k-u6-sum(R))
    a = k-sum(G)
    b = -sum(i*v for i,v in enumerate(G,11))
    g18 = int(variation==40)
    G += [17*a-b+g18,b-16*a-2*g18,g18]
    table = []
    for g,h,r,z in zip(G,H,R,Z,strict=True):
        table.extend([h-z,z,g-h-r+z,r-z])
    return tuple(table)


MOVES = small_columns([margins([0]*SIZE,t)
                       for t in [*GAPS,*range(24,28),*range(34,38),40]])


def balance(table):
    """Make both signs accessible and put the same repair on both sides."""
    flow = sum(max(v,0)*(p-q)//2 for v,(_,p,q) in zip(table,LINKS))
    cost = sum(g*max(v,0) for v,(g,p,q) in zip(table,LINKS))
    return cost+11*(abs(flow)+2),flow


def shorten(table):
    best = table
    best_n = balance(table)[0]
    for _ in range(20):
        prev = table
        for direction in MOVES:
            updated = reduce_by(table,direction)
            if updated!=table:
                table = updated
                n,_ = balance(table)
                if n<best_n:
                    best,best_n = table,n
        if table==prev:
            break
    return best


def walk(table,sign):
    _,flow = balance(table)
    counts = {e:max(0,sign*v) for e,v in zip(LINKS,table)}
    counts[11,-1,1] += max(0,flow)+1
    counts[11,1,-1] += max(0,-flow)+1
    ring = []
    p = 1
    while True:
        for g in GAPS:
            ring += [g*p]*counts[g,p,p]
            counts[g,p,p] = 0
        for g in GAPS:
            if counts[g,p,-p]:
                counts[g,p,-p] -= 1
                ring.append(g*p)
                p = -p
                break
        else:
            assert not any(counts.values()) and p==1
            return tuple(ring)


def contribution(g,p,q):
    points = [0,3-p,6,g,g+3-q,g+6]
    out = Counter()
    # Allocate windows by their starting slot in the gap [0,g).
    for start in range(g):
        H = [sum(start<=a<start+s for a in points) for s in range(11)]
        for s,t in PAIRS:
            # Both windows end together. Remove the first s−t taps.
            out[s,t] += H[s]**2*(H[s]-H[s-t])
    return [out[i] for i in PAIRS]


TAPS = {e:contribution(*e) for e in LINKS}
SPINS = {e:(0 if e[0] in (12,13) else (e[1]+e[2])//2) for e in LINKS}


def measure(ring):
    history = Counter((abs(r),1 if r>0 else -1,1 if s>0 else -1)
                      for r,s in zip(ring,ring[1:]+ring[:1]))
    y = tuple(sum(c*TAPS[e][i] for e,c in history.items()) for i in range(55))
    w = sum(c*SPINS[e] for e,c in history.items())
    return sum(map(abs,ring)),w,y


def detects(values,limits):
    return sum(1<<i for i,v in enumerate(values) if abs(v)>limits[i])


def candidate(record,limits):
    x = coordinates(record)
    original = detects([dot(RAW[i],x) for i in PAIRS],limits)
    missed = tuple(i for j,i in enumerate(PAIRS) if not (original>>j)&1)
    best = None
    for d in alternatives(x,missed):
        table = shorten(margins(d))
        n,_ = balance(table)
        if best and n>=best[0]:
            continue
        delta = [dot(RAW[i],d) for i in PAIRS]
        assert dot(table,[SPINS[e] for e in LINKS])==dot(d,W)!=0
        assert [dot(table,col) for col in zip(*(TAPS[e] for e in LINKS))]==delta
        mask = detects(delta,limits)
        assert mask&~original==0
        best = n,mask,table
    return best


def bits(x):
    while x:
        b = x&-x
        x -= b
        yield b


def cover(masks,k):
    """Return a detecting set, or a smaller list certifying exclusion."""
    used = set()
    ordered = sorted(masks,key=int.bit_count)

    def visit(chosen,left,blocked):
        busy = count = 0
        for q in ordered:
            if chosen&q:
                continue
            opts = q&~blocked
            if not opts:
                used.add(q)
                return None
            if busy&opts:
                continue
            used.add(q)
            if count==0:
                first = opts
            busy |= opts
            count += 1
            if count>left:
                return None
        if not count:
            return chosen
        for bit in bits(first):
            result = visit(chosen|bit,left-1,blocked)
            if result is not None:
                return result
            blocked |= bit
        return None
    return visit(0,k,0),used


def compress(pool,k):
    # Smallest maximum length among this particular finite pool.
    levels = sorted(set(n for n,_ in pool.values()))
    lo,hi = -1,len(levels)
    while lo+1<hi:
        mid = (lo+hi)//2
        result,_ = cover([q for q,(n,_) in pool.items() if n<=levels[mid]],k)
        if result is None:
            hi = mid
        else:
            lo = mid
    cutoff = levels[min(hi,len(levels)-1)]
    order = sorted([q for q,(n,_) in pool.items() if n<=cutoff],
                   key=lambda q:(q.bit_count(),pool[q][0],q))
    retained = []
    for q in order:
        if all(q&r!=r for r in retained):
            retained.append(q)
    result,needed = cover(retained,k)
    if result is None:
        retained = [q for q in retained if q in needed]
        assert cover(retained,k)[0] is None
    return [tuple(walk(pool[q][1],s) for s in (1,-1)) for q in retained]


def pad(ring):
    i = next(i for i,v in enumerate(ring) if v>0)
    return ring[:i]+(18,)+ring[i:]


def text(seq):
    return " ".join(map(str,seq))


def trials(r,samples,score,chosen):
    limits = [int(score*w) for w in WEIGHTS]
    if r==10:
        rings = [((13,11,-g,-11),(-13,-11,g,11)) for g in (14,16,17)]
    else:
        pool = {}
        for old in samples:
            n,mask,t = candidate(old,limits)
            if n<=100000 and (mask not in pool or pool[mask][0]>n):
                pool[mask] = n,t
        rings = compress(pool,r)

    rows = []
    masklist = []
    ok = True
    for i,(a,b) in enumerate(rings,1):
        n,w,x = measure(a)
        m,v,y = measure(b)
        assert n==m and w!=v and max(a)>0 and max(b)>0
        delta = sub(x,y,1)
        mask = detects(delta,limits)
        masklist.append(mask)
        if score:
            ok &= any(100*abs(delta[j])>99*score*WEIGHTS[j] for j in chosen)
        if i==1 or r==10:
            p,wa,u = measure(pad(a))
            q,wb,z = measure(pad(b))
            assert p==q==n+18 and sub(u,z,1)==delta and wa-wb==w-v
        rows.append((r,i,n,text(a),text(b),w,v,text(x),text(y)))

    largest = max(v[2] for v in rows)
    if r==10:
        assert [v[2] for v in rows]==[49,51,52]
        assert not any(masklist)
        start = 69
    else:
        start = max(69,largest+22)
    sufficient = cover(masklist,r if r<10 else 55)[0] is None
    bounds = [69] if r==10 else [10000,50000,100000]
    targets = [int(sufficient and start<=x) for x in bounds]
    if r==10:
        targets = ["","","",*targets]
    else:
        targets.append("")
    return (rows,(r,score,len(rows),largest,int(sufficient),start if sufficient else ""),
            (r,*targets,int(ok) if score else "",3 if r==10 else 1))


def main():
    source_rows = source("witnesses")
    data,limits,controls = [],[],[]
    for row in source("search"):
        if row["kind"]=="pilot":
            continue
        r = int(row["budget"])
        indices = [PAIRS.index(tuple(map(int,p.split(".")))) for p in row["pairs"].split()]
        samples = [x for x in source_rows if int(x["budget"])==r]
        pairs,summary,checks = trials(r,samples,Fraction(row["separation"]),indices)
        data.extend(pairs)
        limits.append(summary)
        controls.append(checks)
        print("237",summary,flush=True)
    save("pairs","budget id n left right W_left W_right Y_left Y_right",data)
    save("coverage","budget mu count largest excludes start",limits)
    save("controls","budget by10000 by50000 by100000 by69 reduced_error padded",controls)


if __name__=="__main__":
    main()
