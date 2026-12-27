"""233. Verify measurements, lift, sufficiency and all 55 exclusions from scratch."""
import csv
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import ceil, floor, gcd
from pathlib import Path


if not __debug__:
    raise SystemExit("Assertions required (omit -O).")

HERE = Path(__file__).resolve().parent
KEYS = "k C5 C6 U6 C7 S7 U7 C8 S8 U8 C9 S9 U9".split()
GAPS = list(range(11,19))
SIGNS = (1,-1)
LINKS = list(product(GAPS,SIGNS,SIGNS))
ITEMS = [(s,t) for t in range(1,11) for s in range(t,11)]
W = (0,0)
SEVEN = ((6,2),(7,3),(7,7),(9,5),(9,9),(10,4),(10,10))
TEN = ((1,1),(6,1),(7,3),(8,1),(8,3),(9,1),(9,9),(10,1),(10,3),(10,8))


def data(name):
    with (HERE/f"{name}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def inner(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))


def weight(i):
    s,t = i
    return s*s*t


def offsets(p):
    return {0,2,6} if p==1 else {0,4,6}


def extract(g,p,q):
    # Assign endpoints from the final mark of p through the slot preceding
    # the final mark of q. Only these two groups can affect a window here.
    marks = offsets(p) | {j+g for j in offsets(q)}
    A = Counter()
    A[W] = (p+q)//2 if g==11 or g>=14 else 0
    v = Counter(k=1)
    for end in range(6,g+6):
        d = {end-j for j in marks if 0<=end-j<10}
        h = [sum(j<s for j in d) for s in range(11)]
        for s,t in ITEMS:
            A[s,t] += h[s]*h[s]*h[t]
        if 0 in d:
            for j in d:
                if j>=5:
                    v[f"C{j}"] += 1
                if j>=7:
                    v[f"S{j}"] += sum(0<k<j for k in d)
                if j>=6:
                    v[f"U{j}"] += int(2 in d)
    return A,v


TEMPLATES = {edge:extract(*edge) for edge in LINKS}


def address(d):
    """Construct a signed table matching the reconstruction convention."""
    x = dict(zip(KEYS,d,strict=True))
    M = Counter()
    for i in (7,8,9):
        M[i+4,1,1] = x[f"U{i}"]
        M[i+4,-1,-1] = x[f"S{i}"]-x[f"U{i}"]
    M[13,-1,-1] += x["S7"]-2*x["C5"]
    for j in range(5,10):
        g = j+6
        gcount = x[f"C{j}"]-(x["k"] if j==6 else x.get(f"S{j}",0))
        M[g,1,-1] = gcount-M[g,-1,-1]-M[g,1,1]
    M[16,-1,-1] = x["U6"]-sum(v for (g,i,j),v in M.items() if i<0)
    M[16,1,1] = x["k"]-x["U6"]-sum(v for (g,i,j),v in M.items() if j>0)
    M[16,1,-1] = -sum(v for (g,i,j),v in M.items() if i>j)
    # A single (+,−) at 17 in place of one at 16 changes length by 1.
    excess = length(M)
    M[17,1,-1] = -excess
    M[16,1,-1] += excess
    assert length(M)==0
    assert all(sum(M[e]*TEMPLATES[e][1][k] for e in M)==x[k] for k in KEYS)
    return M


def length(M):
    return sum(g*c for (g,p,q),c in M.items())


def evaluate(M):
    return {r:sum(M[e]*TEMPLATES[e][0][r] for e in M) for r in ITEMS+[W]}


def reconstruct(d):
    E = address(d)
    A,B = +E,-E
    for table in (A,B):
        table[11,1,-1] += 1
        table[11,-1,1] += sum(c for (g,p,q),c in table.items() if p==1 and q==-1)
        assert table[11,-1,1]>0 and table[11,1,-1]>0
        assert sum((p-q)*c for (g,p,q),c in table.items())==0
    assert length(A)==length(B)
    assert all(A[e]-B[e]==E[e] for e in LINKS)
    return A,B


def table():
    units = [evaluate(address([int(i==j) for i in range(13)])) for j in range(13)]
    matrix = {r:tuple(u[r] for u in units) for r in ITEMS+[W]}
    rows = data("readings")
    assert len(rows)==56
    assert {(int(r["s"]),int(r["t"])):tuple(int(r[k]) for k in KEYS) for r in rows}==matrix
    for i,u in enumerate(units):
        assert inner([u[r] for r in SEVEN],[-10,-6,3,6,-3,-6,3])==6*u[W]
        A = [u.get((s,1),0) for s in range(11)]
        assert A[5]==3*A[1]
        assert u[10,10]==u[10,8]+A[9]+A[10]
        assert u[6,6]==2*u[6,3]
        assert all(u[s,s]%6==s*A[1]%6 for s in range(1,11))
        for s in range(3,11):
            extra = int(KEYS[i].startswith("U") and int(KEYS[i][1:])<s)
            assert u[s,3]==sum(A[s-2:s+1])+A[1]+2*extra
        assert (6*u[W]==3*(u[10,10]-u[9,9])+6*(A[9]-u[10,3]+u[8,3]-u[7,3])
                +39*A[1]-4*A[6])
    return matrix


def bezout(x,y):
    if y==0:
        return abs(x),1 if x>=0 else -1,0
    g,a,b = bezout(y,x%y)
    return g,b,a-(x//y)*b


def fails(M,limits):
    # Vector convention: constant at index 0. Contract the remaining rows
    # under the integer parameterization of each attainable first equation.
    pending = sorted(limits,key=lambda i:limits[i])
    rows = [[0,*M[i]] for i in pending+[W]]

    def go(rows,j):
        if not any(rows[0][1:]) and j<len(pending):
            return abs(rows[0][0])<=limits[pending[j]] and go(rows[1:],j+1)
        if j==len(pending):
            return any(rows[0])
        top = rows[0]
        bound = limits[pending[j]]
        g = gcd(*top[1:])
        assert g>0
        for t in range(2,len(top)):
            a,b = top[1],top[t]
            if b:
                d,u,v = bezout(a,b)
                for row in rows:
                    x,y = row[1],row[t]
                    row[1],row[t] = x*u+y*v,(a*y-b*x)//d
        assert abs(top[1])==g and not any(top[2:])
        for v in range(-bound,bound+1):
            if (v-top[0])%g==0:
                q = (v-top[0])//top[1]
                reduced = [[r[0]+q*r[1],*r[2:]] for r in rows[1:]]
                if go(reduced,j+1):
                    return True
        return False
    return go(rows,0)


def covers(budget,witnesses,mu):
    # Each 1 in a reading's bit field means that this reading alone would
    # detect that witness. Any admissible subset must cover the entire field.
    def mask(i):
        b = floor(mu*weight(i))
        return sum(1<<j for j,Y in enumerate(witnesses) if abs(Y[i])>b)

    columns = set(map(mask,ITEMS))
    maximal = [x for x in columns if not any(x!=y and (x&y)==x for y in columns)]
    options = {1<<j:[x for x in maximal if x&(1<<j)] for j in range(len(witnesses))}
    ordered = sorted(options,key=lambda b:len(options[b]))

    @lru_cache(None)
    def visit(todo,left):
        if not todo:
            return True
        if not left:
            return False
        uncovered = todo
        needed = 0
        for b in ordered:
            if b&uncovered:
                needed += 1
                if needed>left or not options[b]:
                    return False
                if needed==1:
                    first = b
                for col in options[b]:
                    uncovered &= ~col
                if not uncovered:
                    break
        return any(visit(todo&~col,left-1) for col in options[first])
    return visit((1<<len(witnesses))-1,budget)


def round_trip(y):
    for signs in ([1]*10,[-1]*10,[1,-1]*5):
        Z = {i:y[i]+Fraction(33*weight(i)*s,10000) for i,s in zip(TEN,signs)}

        def recover(i,r=0,step=1):
            v = round((Z[i]-r)/step)*step+r
            assert v==y[i]
            return v

        m,a6,y73,a8,a9,a10 = [recover(i) for i in TEN if weight(i)<150]
        l9 = recover((9,9),9*m,6)
        l10 = recover((10,8),10*m-a10-a9,6)+a10+a9
        y83 = recover((8,3),m+a8+y73,2)
        y103 = recover((10,3),m+a8+a9+a10,2)
        assert 6*y[W]==39*m-4*a6+6*(a9-y103+y83-y73)+3*(l10-l9)


def literal(M):
    # Use a separate closed walk by inserting excursions on return.
    roads = {p:[] for p in SIGNS}
    for (g,p,q),c in M.items():
        roads[p].extend([(g,q)]*c)
    route = [(0,next(p for p in SIGNS if roads[p]))]
    end = []
    while route:
        _,p = route[-1]
        if roads[p]:
            route.append(roads[p].pop())
        else:
            end.append(route.pop())
    assert not any(roads.values())
    path = list(reversed(end))
    assert path[0][1]==path[-1][1]
    n = length(M)
    binary = []
    for (_,p),(g,q) in zip(path,path[1:]):
        binary.extend(int(i in offsets(p)) for i in range(g))
    assert len(binary)==n
    direct = Counter()
    for i in range(n):
        window = [0]
        for s in range(1,11):
            window.append(window[-1]+binary[(i-s+1)%n])
            for t in range(1,s+1):
                direct[s,t] += window[s]**2*window[t]
    for d in (6,8,9):
        direct[W] += sum(binary[i]*(binary[i+2-n]-binary[i+d-2-n])*binary[i+d-n]
                         for i in range(n))
    y = evaluate(M)
    assert all(y[i]==direct[i] for i in y)
    round_trip(y)
    return y


def lift_test(row,d,menu,mu):
    a,b = reconstruct(d)
    n = length(a)
    if n<69:
        add = max(22,69-n)
        count,rem = divmod(add,11)

        for j in range(count):
            g = 11+max(0,min(7,rem-7*j))
            a[g,1,1] += 1
            b[g,1,1] += 1
        n += add
    assert int(row["n"])==n==length(a)==length(b)
    left,right = literal(a),literal(b)
    assert int(row["W_left"])==left[W] and int(row["W_right"])==right[W]
    assert Fraction(row["separation"])==mu
    assert int(row["rings"])==2
    distance = []
    for i in menu:
        l,r = Fraction(left[i],n*weight(i)),Fraction(right[i],n*weight(i))
        distance.append(abs(l-(l+r)/2))
    assert max(distance)==mu/(2*n)


def controls():
    rows = {(r["test"],int(r["size"])):r for r in data("controls")}
    assert len(rows)==8
    for k in (1,2):
        count = 0
        for g in product(GAPS,repeat=k):
            for p in product(SIGNS,repeat=k):
                literal(Counter((g[i],p[i],p[(i+1)%k]) for i in range(k)))
                count += 1
        assert count==int(rows["small",k]["rings"])
    d = [dict(U7=1,U8=-2,U9=2).get(k,0) for k in KEYS]
    row = rows["same_W",7]
    assert row["W_left"]==row["W_right"]
    assert d[5]-2*d[6]==-2
    lift_test(row,d,SEVEN,Fraction(0))
    return rows


def main():
    matrix = table()
    tests = controls()
    rows = data("search")
    bad = data("witnesses")
    assert len(rows)==7 and {int(r["budget"]) for r in bad}==set(range(6,11))
    scores = {}
    pilots = set()
    for r in rows:
        k = int(r["budget"])
        menu = tuple(tuple(map(int,s.split("."))) for s in r["pairs"].split())
        assert len(set(menu))==len(menu)==k and all(i in ITEMS for i in menu)
        mu = Fraction(r["separation"])
        assert mu>=0
        strict = {i:ceil(mu*weight(i))-1 for i in menu} if mu else {}
        assert list(map(int,r["strict_raw_limits"].split()))==list(strict.values())
        if mu:
            assert not fails(matrix,strict)
        assert fails(matrix,{i:floor(mu*weight(i)) for i in menu})
        if r["kind"]=="pilot":
            pilots.add(menu)
            continue
        assert r["kind"]==("best" if mu else "ambiguous")
        scores[k] = mu
        witnesses = [v for v in bad if int(v["budget"])==k]
        assert len(witnesses)==int(r["count"])
        arrays = []
        n0 = []
        selected = tests["attained",k]
        for j,x in enumerate(witnesses,1):
            assert j==int(x["id"])
            d = [int(x[i]) for i in KEYS]
            A,B = reconstruct(d)
            assert length(A)==int(x["n0"]) and x["start"]==r["start"]
            n0.append(length(A))
            left,right = evaluate(A),evaluate(B)
            diff = {i:left[i]-right[i] for i in left}
            assert all(inner(coeff,d)==diff[i] for i,coeff in matrix.items())
            assert diff[W]==int(x["deltaW"])!=0
            arrays.append(diff)
            if int(selected["id"])==j:
                lift_test(selected,d,menu,mu)
        assert 1<=int(selected["id"])<=len(witnesses)
        assert max(69,max(n0)+22)==int(r["start"])
        assert not covers(k,arrays,mu)
    assert pilots=={SEVEN,TEN}
    assert set(scores)==set(range(6,11))
    print("233: checked 55 raw rows, 272 small rings and",len(bad),"witnesses")
    print("233: verified optimal separations",*[str(scores[k]) for k in sorted(scores)])


if __name__=="__main__":
    main()
