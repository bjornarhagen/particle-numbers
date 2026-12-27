"""233. Optimize the measurement menu and emit finite exclusion certificates."""
import csv
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path


HERE = Path(__file__).resolve().parent
COORDS = "k C5 C6 U6 C7 S7 U7 C8 S8 U8 C9 S9 U9"
ALL = [(s,t) for s in range(1,11) for t in range(1,s+1)]
PAIRS = [(s,t) for s,t in ALL if (s,t)==(1,1) or s>5 and (s,t)!=(6,6)]
SEVEN = [(6,2),(7,3),(7,7),(9,5),(9,9),(10,4),(10,10)]
TEN = [(1,1),(6,1),(7,3),(8,1),(8,3),(9,1),(9,9),(10,1),(10,3),(10,8)]
WEIGHTS = [s*s*t for s,t in PAIRS]
SCORES = sorted({F(i,w) for w in WEIGHTS for i in range(w//150+1)})


def save(name,columns,data):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(data)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def step(x,y,c):
    return [a-c*b for a,b in zip(x,y,strict=True)]


def unit(i):
    return [int(i==j) for j in range(13)]


def forms(d):
    k,c5,c6,u6,c7,s7,u7,c8,s8,u8,c9,s9,u9 = d
    counts = [3*k,0,k,0,k,c5,c6,c7,c8,c9]

    T = {(6,2):k-u6,(6,4):u6,(7,2):s7-u7,(7,5):u7,
         (8,2):s8-u8,(8,6):u8,(9,2):s9-2*c5+s7-u9,(9,7):u9,
         (9,4):c5-s7+u7,(9,5):c5-u7}
    W = k-2*u6+s8-2*u8+s9-2*c5+s7-2*u9
    Y = {}
    for s,t in ALL:
        v = 0
        for a,b,c in product(range(s),range(s),range(t)):
            x,y,z = sorted((a,b,c))
            v += counts[z-x] if x==y or y==z else T.get((z-x,z-y),0)
        Y[s,t] = v
    assert 6*W==dot([Y[r] for r in SEVEN],[-10,-6,3,6,-3,-6,3])
    assert 6*W==dot([Y[r] for r in TEN],[39,-4,-6,0,6,9,-3,3,-6,3])
    assert Y[10,10]==Y[10,8]+Y[10,1]+Y[9,1]
    assert Y[5,1]==3*Y[1,1] and Y[6,6]==2*Y[6,3]
    for j in range(3,11):
        assert Y[j,3]==sum(Y[i,1] for i in (j,j-1,j-2))+3*k+2*sum(
            T.get((i,i-2),0) for i in range(6,j))
    return Y,W


BASIS = [forms(unit(i)) for i in range(13)]
MATRIX = {r:[Y[r] for Y,_ in BASIS] for r in ALL}
ROWS = [MATRIX[r] for r in PAIRS]
WINDING = [w for _,w in BASIS]


def bits(x):
    while x:
        bit = x & -x
        yield bit.bit_length()-1
        x ^= bit


def detect(x,limits):
    return sum(1<<j for j,r in enumerate(ROWS) if abs(dot(r,x))>limits[j])


def find_difference(sensors,limits):
    """Eliminate on an integer basis of the remaining free coordinates."""
    ids = sorted(bits(sensors),key=lambda i:limits[i])
    free = [unit(i) for i in range(13)]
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
                pivots.append((a,abs(c),z,limits[i]))
                break
            # Swap, sign and integer shear operations all preserve the lattice.
            for u,v in enumerate(coeff):
                if u!=j and v:
                    q = (2*v+c)//(2*c)
                    coeff[u] -= q*c
                    free[u] = step(free[u],free[j],q)

    changing = [x for x in free if dot(x,WINDING)]
    if changing:
        return min(changing,key=lambda x:(detect(x,limits).bit_count(),sum(map(abs,x))))

    def choose(h,x):
        if h==len(pivots):
            if dot(x,WINDING) and all(abs(dot(x,ROWS[i]))<=limits[i] for i in ids):
                return x
            return None
        a,c,z,lim = pivots[h]
        current = dot(a,x)
        for q in range(-((lim+current)//c),(lim-current)//c+1):
            answer = choose(h+1,step(x,z,-q))
            if answer is not None:
                return answer
    return choose(0,[0]*13)


def limits(mu,strict):
    # Strict gives |Y_i d|<mu*w_i. At equality use ≤ instead.
    return [(mu.numerator*w-int(strict))//mu.denominator for w in WEIGHTS]


def search(budget,mu):
    lim = limits(mu,False)
    known = {}

    def keep(x):
        d = detect(x,lim)
        if any(d&q==q for q in known):
            return
        for q in [q for q in known if d&q==d]:
            del known[q]
        known[d] = x

    # Seed with sparse differences to get short lists to branch on.
    for i in range(13):
        if WINDING[i]:
            keep(unit(i))
    for i,j in combinations(range(13),2):
        for c in (1,-1,2,-2):
            x = step(unit(i),unit(j),c)
            if dot(x,WINDING):
                keep(x)
    for i in (4,7,10):
        keep(step([2*y for y in unit(i)],unit(i+1),3))

    def branch(selected,forbidden,left):
        pending = [q&~forbidden for q in known if not q&selected]
        if not pending:
            d = find_difference(selected,lim)
            if d is None:
                return selected
            keep(d)
            pending = [detect(d,lim)&~forbidden]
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

    result = branch(0,0,budget)
    return result,list(known.values())



EDGES = list(product(range(11,19),(-1,1),(-1,1)))


def lift(d):
    """Determinant-one signed reconstruction, then balance the two sides."""
    k,c5,c6,u6,c7,s7,u7,c8,s8,u8,c9,s9,u9 = d
    G = [c5,c6-k,c7-s7,c8-s8,c9-s9]
    H = [s7-u7,s8-u8,s9-2*c5+s7-u9,0,0]
    R = [u7,u8,u9,0,0]
    q = k-sum(G)
    length = dot(G,range(11,16))
    G += [17*q+length,-16*q-length,0]
    H += [u6-sum(H),0,0]
    R += [k-u6-sum(R),0,0]
    signed = {}
    for g,(a,b,c) in enumerate(zip(G,H,R),11):
        signed[g,-1,-1] = b
        signed[g,-1,1] = 0
        signed[g,1,-1] = a-b-c
        signed[g,1,1] = c
    A,B = [{e:max(0,sign*signed[e]) for e in EDGES} for sign in (1,-1)]
    back = sum(A[g,1,-1] for g in range(11,19))
    for M in (A,B):
        M[11,1,-1] += 1
        M[11,-1,1] += 1+back
        assert sum((p-q)*v for (g,p,q),v in M.items())==0
    n,m = [sum(g*v for (g,p,q),v in M.items()) for M in (A,B)]
    assert n==m
    return n,A,B


def marks(p):
    return (0,3-p,6)


def contribution(edge):
    g,p,q = edge
    W = 0 if g in (12,13) else (p+q)//2
    out = dict.fromkeys(ALL,0)
    # Charge the left group's standalone counts plus the interaction.
    for i in range(16):
        a = [sum(i-s<x<=i for x in marks(p)) for s in range(11)]
        b = [sum(i-s<g+x<=i for x in marks(q)) for s in range(11)]
        for s,t in ALL:
            out[s,t] += (a[s]+b[s])**2*(a[t]+b[t])-b[s]**2*b[t]
    return out,W


LOCAL = {e:contribution(e) for e in EDGES}


def accumulated(M):
    Y = {r:sum(v*LOCAL[e][0][r] for e,v in M.items()) for r in ALL}
    return Y,sum(v*LOCAL[e][1] for e,v in M.items())


def trial(d):
    n,A,B = lift(d)
    diff = {e:A[e]-B[e] for e in EDGES}
    Y,W = accumulated(diff)
    assert all(Y[r]==dot(MATRIX[r],d) for r in ALL) and W==dot(WINDING,d)
    return n,Y,W


def cycle(M,extra):
    # Spread any common padding over new positive loops.
    M = M.copy()
    count,rem = divmod(extra,11)
    for _ in range(count):
        add = min(7,rem)
        M[11+add,1,1] += 1
        rem -= add
    assert not rem
    edges = []
    p = 1
    while True:
        for g in range(11,19):
            edges += [(g,p,p)]*M[g,p,p]
            M[g,p,p] = 0
        for g in range(11,19):
            if M[g,p,-p]:
                M[g,p,-p] -= 1
                edges.append((g,p,-p))
                p = -p
                break
        else:
            assert not any(M.values()) and p==1
            return edges


def literal(edges):
    x = []
    M = dict.fromkeys(EDGES,0)
    for g,p,q in edges:
        x += [int(i in marks(p)) for i in range(g)]
        M[g,p,q] += 1
    window = [None]
    for s in range(1,11):
        window.append([sum(x[i-j] for j in range(s)) for i in range(len(x))])
    Y = {(s,t):sum(h*h*k for h,k in zip(window[s],window[t])) for s,t in ALL}
    W = sum((p+q)//2 for g,p,q in edges if g not in (12,13))
    assert (Y,W)==accumulated(M)
    assert 6*W==dot([Y[r] for r in SEVEN],[-10,-6,3,6,-3,-6,3])
    assert all(Y[s,s]%6==s*Y[1,1]%6 for s in range(1,11))
    for pattern in range(3):
        assert decode(Y,pattern)==W
    return Y,W


def decode(Y,pattern):
    # Test on raw errors after undoing the normalization.
    def nearest(v,c=0,h=1):
        return c+h*((v-c+h*F(1,2))//h)

    values = []
    for i,(s,t) in enumerate(TEN):
        sign = (1,-1,(-1)**i)[pattern]
        values.append(Y[s,t]+F(sign*99*s*s*t,30000))
    m,a6,v7,a8,v8,a9,l9,a10,v10,g = values
    m,a6,v7,a8,a9,a10 = map(nearest,(m,a6,v7,a8,a9,a10))
    a7mod2 = (v7-a6)%2
    v8 = nearest(v8,a8+a7mod2+a6+m,2)
    v10 = nearest(v10,a10+a9+a8+m,2)
    l9 = nearest(l9,9*m,6)
    l10 = nearest(g+a10+a9,10*m,6)
    return F(l10-l9+2*(a9-v10+v8-v7)+13*m,2)-F(2*a6,3)


def controls():
    for k in (1,2):
        count = 0
        for signs in product((-1,1),repeat=k):
            for gaps in product(range(11,19),repeat=k):
                literal(list(zip(gaps,signs,signs[1:]+signs[:1])))
                count += 1
        yield ("small",k,count,"","","","","")
    d = [0]*13
    d[6],d[9],d[12] = 1,-2,2
    n,Y,W = trial(d)
    assert all(not Y[i] for i in SEVEN)
    assert W==0 and d[5]-2*d[6]==-2
    yield control("same_W",7,1,d,SEVEN,F(0))


def control(label,r,j,d,menu,score):
    n,A,B = lift(d)
    extra = 0 if n>=69 else max(22,69-n)
    a,w = literal(cycle(A,extra))
    b,v = literal(cycle(B,extra))
    raw = {i:a[i]-b[i] for i in ALL}
    assert (n,raw,w-v)==trial(d)
    for s,t in menu:
        left,right = [F(y[s,t],(n+extra)*s*s*t) for y in (a,b)]
        mid = (left+right)/2
        assert abs(mid-left)==abs(mid-right)<=score/(2*(n+extra))
    assert max(F(abs(raw[s,t]),s*s*t) for s,t in menu)==score
    return label,r,2,j,n+extra,w,v,score


def optimum(r):
    lo,hi = -1,len(SCORES)
    success = None
    while lo+1<hi:
        mid = (lo+hi)//2
        solution,ds = search(r,SCORES[mid])
        if solution is None:
            hi = mid
            cert = ds
        else:
            lo = mid
            success = solution
    return SCORES[hi],cert,success


def subset(menu):
    return sum(1<<PAIRS.index(i) for i in menu)


def example(menu):
    # Highest strict score reached by this particular subset.
    return next(mu for mu in reversed(SCORES) if mu==0 or
                find_difference(subset(menu),limits(mu,True)) is None)


def output(kind,r,menu,mu,count,start):
    at = " ".join(str(s)+"."+str(t) for s,t in menu)
    lim = limits(mu,True)
    strict = " ".join(str(lim[PAIRS.index(i)]) for i in menu) if mu else ""
    return kind,r,at,mu,strict,count,start


def main():
    matrix = [[s,t,*MATRIX[s,t]] for s,t in ALL]+[[0,0,*WINDING]]
    save("readings","s t "+COORDS,matrix)
    tests = list(controls())
    records = []
    bad = []
    for menu in (SEVEN,TEN):
        records.append(output("pilot",len(menu),menu,example(menu),"",""))
    for r in range(6,11):
        mu,ds,success = optimum(r)
        menu = [PAIRS[i] for i in bits(success)] if success else SEVEN[:r]
        for i in PAIRS:
            if len(menu)<r and i not in menu:
                menu.append(i)
        assert not mu or find_difference(subset(menu),limits(mu,True)) is None
        # Prefer short literal witnesses among those attaining the bound.
        active = []
        lifted = []
        for j,d in enumerate(ds,1):
            n,Y,W = trial(d)
            assert W
            if all(abs(Y[s,t])<=mu*s*s*t for s,t in menu):
                active.append((n,j,d))
            lifted.append([r,j,W,n,*d])
        start = max(69,22+max(row[3] for row in lifted))
        bad.extend(row+[start] for row in lifted)
        _,j,d = min(active)
        tests.append(control("attained",r,j,d,menu,mu))
        records.append(output("best" if mu else "ambiguous",r,menu,mu,len(ds),start))
        print(r,"score",mu,"witnesses",len(ds),"from",start,flush=True)
    save("search","kind budget pairs separation strict_raw_limits count start",records)
    save("witnesses","budget id deltaW n0 "+COORDS+" start",bad)
    save("controls","test size rings id n W_left W_right separation",tests)


if __name__=="__main__":
    main()
