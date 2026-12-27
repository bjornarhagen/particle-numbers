"""238. Test universal responses against adaptive measurement choices."""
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


def contribution(g,p,q):
    points = [0,3-p,6,g,g+3-q,g+6]
    out = Counter()
    # Allocate windows by their starting slot in the gap [0,g).
    for start in range(g):
        H = [sum(start<=a<start+s for a in points) for s in range(11)]
        for s,t in PAIRS:
            out[s,t] += H[s]**2*(H[s]-H[s-t])
    return [out[i] for i in PAIRS]


TAPS = {e:contribution(*e) for e in LINKS}
SPINS = {e:(0 if e[0] in (12,13) else (e[1]+e[2])//2) for e in LINKS}


def bits(x):
    while x:
        bit = x & -x
        yield bit.bit_length()-1
        x ^= bit



ROWS = [RAW[i] for i in PAIRS]
TAPS_ORDER = tuple(zip(*(TAPS[e] for e in LINKS)))
W_ORDER = [SPINS[e] for e in LINKS]


@lru_cache(None)
def lifted(d):
    return shorten(margins(d))


def size(d):
    return balance(lifted(d))[0]


def intervals(mu,reverse,fixed):
    bounds = []
    for i,w in zip(PAIRS,WEIGHTS):
        ell = int(mu*w)
        bounds.append((-ell,ell) if fixed else (-ell,0) if i in reverse else (0,ell))
    return bounds


def detector(d,bounds):
    return sum(1<<j for j,(lo,hi) in enumerate(bounds) if not lo<=dot(d,ROWS[j])<=hi)


def primitive(x):
    g = gcd(*x)
    return tuple(t//g for t in x)


def difference(sensors,bounds):
    """Contract the queried rows as in 233, with asymmetric intervals."""
    ids = sorted(bits(sensors),key=lambda i:bounds[i][1]-bounds[i][0])
    free = list(UNITS)
    pivots = []
    for i in ids:
        a = ROWS[i]
        coeff = [dot(a,x) for x in free]
        while any(coeff):
            j = min((j for j,c in enumerate(coeff) if c),key=lambda j:abs(coeff[j]))
            c = coeff[j]
            if sum(bool(y) for y in coeff)==1:
                z = free.pop(j)
                if c<0:
                    z = [-x for x in z]
                pivots.append((a,abs(c),z,bounds[i]))
                break
            # Swap, sign and integer shear operations all preserve the lattice.
            for u,v in enumerate(coeff):
                if u!=j and v:
                    q = (2*v+c)//(2*c)
                    coeff[u] -= q*c
                    free[u] = sub(free[u],free[j],q)

    small_columns(free)
    changing = [primitive(x) for x in free if dot(x,W)]
    if changing:
        # Both signs are feasible. Prefer a short direction with few detectors.
        candidates = changing+[tuple(-y for y in x) for x in changing]
        return min(candidates,key=lambda x:(size(x)//200,detector(x,bounds).bit_count(),size(x)))

    def choose(h,x):
        if h==len(pivots):
            if dot(x,W) and all(bounds[i][0]<=dot(x,ROWS[i])<=bounds[i][1] for i in ids):
                return x
            return None
        a,c,z,(lo,hi) = pivots[h]
        v = dot(x,a)
        for q in range(-((v-lo)//c),(hi-v)//c+1):
            answer = choose(h+1,sub(x,z,-q))
            if answer is not None:
                return answer
        return None

    x = choose(0,(0,)*SIZE)
    if x is None:
        return None
    tests = [primitive(x)]
    for seq in (free,list(reversed(free))):
        v = x
        for _ in range(35):
            old = v
            for y in seq:
                v = reduce_by(v,y)
            if old==v:
                break
        tests.append(primitive(v))
    return min(tests,key=size)


def search(r,bounds,initial):
    known = {}

    def keep(x):
        assert dot(x,W)
        d = detector(x,bounds)
        if d in known:
            if size(known[d])>size(x):
                known[d] = x
            return
        if any(d&q==q for q in known):
            return
        for q in [q for q in known if d&q==d]:
            del known[q]
        known[d] = x

    if r==10:
        keep(UNITS[-1])
        assert 0 in known
        return None,list(known.values())

    for x in initial:
        keep(x)
        keep(tuple(-y for y in x))

    def branch(selected,forbidden,left):
        pending = [q&~forbidden for q in known if not q&selected]
        if not pending:
            d = difference(selected,bounds)
            if d is None:
                return selected
            keep(d)
            pending = [detector(d,bounds)&~forbidden]
        pending.sort(key=int.bit_count)
        if not pending[0]:
            return None
        # Every disjoint outstanding set needs a separate reading.
        used = required = 0
        for q in pending:
            if not (used&q):
                used |= q
                required += 1
                if required>left:
                    return None
        for j in bits(pending[0]):
            sol = branch(selected|(1<<j),forbidden,left-1)
            if sol is not None:
                return sol
            forbidden |= 1<<j
        return None


    # Widths through five detect exactly changes of k. The duplicate
    # at (6,6) detects the same changes as (6,3). Use one of each here.
    blocked = sum(1<<j for j,(s,t) in enumerate(PAIRS) if 1<s<=5 or (s,t)==(6,6))
    result = branch(0,blocked,r)
    return (result,[]) if result is not None else (None,list(known.values()))


def length(table):
    return sum(e[0]*v for e,v in zip(LINKS,table,strict=True))


def flow(table):
    return sum((e[1]-e[2])*v for e,v in zip(LINKS,table,strict=True))//2


def center(displacements):
    B = [max(0,-min(col)) for col in zip(*displacements,strict=True)]
    repair = flow(B)
    B[LINKS.index((11,-1,1))] += max(0,repair)+1
    B[LINKS.index((11,1,-1))] += max(0,-repair)+1
    assert flow(B)==0
    for d in displacements:
        candidate = sub(B,d,-1)
        assert min(candidate)>=0 and candidate[1] and candidate[2]
        assert length(B)==length(candidate) and flow(candidate)==0
    return length(B)


def code(pairs):
    return " ".join(f"{s}.{t}" for s,t in pairs)


def test(label,r,mu,menu,seeds,reverse=(),predict=True):
    fixed = label=="fixed"
    bounds = intervals(mu,reverse,fixed)
    preset = sum(1<<PAIRS.index(i) for i in menu)
    if r==9 and label=="positive":
        assert difference(preset,bounds) is None
        failure,pool = preset,[]
    else:
        failure,pool = search(r,bounds,seeds)

    good = failure is None
    start = penalty = shrunk = ""
    checked = []
    strict = ""
    if good:
        tables = [lifted(d) for d in pool]
        n = max(center([x]) for x in tables) if fixed else center(tables)
        start = max(69,n+22)
        if fixed:
            shrunk = int(start<=10000)
        else:
            penalty = Fraction(1,len(tables)+1)
        if mu:
            strict = 1
        for j,(d,x) in enumerate(zip(pool,tables),1):
            assert dot(W_ORDER,x)==dot(d,W)!=0 and length(x)==flow(x)==0
            raw = [dot(x,col) for col in TAPS_ORDER]
            assert all(v==dot(d,row) for v,row in zip(raw,ROWS,strict=True))
            if mu and all(100*abs(raw[i])<=99*mu*WEIGHTS[i] for i in bits(preset)):
                strict = 0
            checked.append((label,r,j,dot(d,W),*d," ".join(map(str,x))))
    failed_pairs = code(PAIRS[i] for i in bits(failure)) if not good else ""
    summary = (label,r,mu,code(reverse),len(pool),start,penalty,failed_pairs)
    print("238",summary,flush=True)
    return (checked,summary,(label,r,int(predict),int(good),strict,shrunk))


def main():
    seeds = source("witnesses")
    shifts = []
    coverage = []
    controls = []
    for row in source("search"):
        if row["kind"]=="pilot":
            continue
        r = int(row["budget"])
        mu = Fraction(row["separation"])
        menu = [tuple(map(int,z.split("."))) for z in row["pairs"].split()]
        old = [coordinates(x) for x in seeds if int(x["budget"])==r]
        candidates = [v for v in old if sum(map(abs,v))<=12]
        candidates += [v for v in UNITS if dot(v,W)]

        def run(*args,**kwargs):
            ds,c,t = test(args[0],r,mu,menu,candidates,*args[1:],**kwargs)
            shifts.extend(ds)
            coverage.append(c)
            controls.append(t)
            return bool(ds)

        run("positive",predict=(r!=9))
        if r==9:
            run("reverse",[(8,3)])
        if r<10:
            run("fixed")

    save("coverage","test budget mu reversed count start penalty failure",coverage)
    save("controls","test budget predict excludes reduced_error by10000",controls)
    save("shifts","test budget id deltaW "+" ".join(KEYS)+" edges",shifts)


if __name__=="__main__":
    main()
