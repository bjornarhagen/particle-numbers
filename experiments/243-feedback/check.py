"""243. Check actual offsets, forbidden boxes and common examples independently."""
import csv
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import floor, gcd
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
MENU = {
    7:[(7,2),(7,3),(8,5),(8,8),(10,3),(10,7),(10,10)],
    8:[(1,1),(6,1),(7,3),(8,3),(9,1),(9,8),(10,3),(10,10)],
    9:[(1,1),(6,1),(7,3),(8,3),(9,1),(9,8),(10,1),(10,3),(10,8)],
    10:[(1,1),(6,1),(7,3),(8,1),(8,3),(9,1),(9,7),(10,1),(10,3),(10,8)]
}
MU = {6:Fraction(0),7:Fraction(1,350),8:Fraction(1,300),
      9:Fraction(1,192),10:Fraction(1,150)}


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



def calibrate():
    # Recompute 233's count rows by taking signed tables on each unit.
    units = [evaluate(address([int(i==j) for i in range(13)])) for j in range(13)]
    return {r:tuple(u[r] for u in units) for r in ITEMS+[W]}


def validate(tables):
    B = Counter()
    for d in tables:
        for e in d:
            B[e] = max(B[e],-d[e])
    imbalance = sum(v*(p-q)//2 for (g,p,q),v in B.items())
    B[11,-1,1] += max(0,imbalance)+1
    B[11,1,-1] += max(0,-imbalance)+1
    for d in [Counter(),*tables]:
        combined = {e:B[e]+d[e] for e in LINKS}
        assert min(combined.values())>=0
        assert combined[11,1,-1]>0 and combined[11,-1,1]>0
        assert sum(v*(p-q) for (g,p,q),v in combined.items())==0
        assert length(combined)==length(B)
    return length(B)+22


def bezout(x,y):
    if y==0:
        return abs(x),1 if x>=0 else -1,0
    g,a,b = bezout(y,x%y)
    return g,b,a-(x//y)*b


def ambiguity(M,limits):
    # Vector convention: constant at index 0. Contract the remaining rows
    # under the integer parameterization of each attainable first equation.
    pending = sorted(limits,key=lambda i:limits[i])
    rows = [[0,*M[i]] for i in pending+[W]]

    def go(rows,j):
        if not any(rows[0][1:]) and j<len(pending):
            return limits[pending[j]][0]<=rows[0][0]<=limits[pending[j]][1] and go(rows[1:],j+1)
        if j==len(pending):
            return any(rows[0])
        top = rows[0]
        lo,hi = limits[pending[j]]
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
        for v in range(lo,hi+1):
            if (v-top[0])%g==0:
                q = (v-top[0])//top[1]
                reduced = [[r[0]+q*r[1],*r[2:]] for r in rows[1:]]
                if go(reduced,j+1):
                    return True
        return False
    return go(rows,0)


def covers(budget,witnesses,mu,choice):
    # Each 1 in a reading's bit field means that this reading alone would
    # detect that witness. Any admissible subset must cover the entire field.
    def mask(i):
        raw = mu*weight(i)
        offset = floor(raw)-2*choice[i]
        assert abs(offset)<=raw
        return sum(1<<j for j,Y in enumerate(witnesses) if abs(2*Y[i]-offset)>raw)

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



def pairs(s):
    return [tuple(map(int,i.split("."))) for i in s.split()]


INDEX = sorted(ITEMS)
OLD8 = {(1,1),(6,1),(7,3),(8,3),(9,8),(10,2),(10,3),(10,9)}
OLD9 = set(MENU[9])-{(1,1)}|{(8,5)}


def entries(field):
    out = {}
    for word in field.split():
        key,value = word.split("=")
        assert 0<=int(key)<55
        i = INDEX[int(key)]
        assert i not in out
        out[i] = value
    return out


def choice(field,L):
    raw = entries(field)
    x = {i:int(raw.get(i,"0")) for i in ITEMS}
    assert all(0<=v<=L[i] for i,v in x.items())
    return x


def exhaustive(L,boxes,endpoints):
    # Condition on one coordinate across ALL boxes at once.
    @lru_cache(None)
    def visit(ids,used):
        if not ids:
            return False
        count = Counter()
        for j in ids:
            left = boxes[j].keys()-used
            if not left:
                return True
            count.update(left)
        i = count.most_common(1)[0][0]
        for v in ((0,L[i]) if endpoints else range(L[i]+1)):
            active = tuple(j for j in ids if i not in boxes[j] or boxes[j][i][0]<=v<=boxes[j][i][1])
            if not visit(active,used|{i}):
                return False
        return True
    return visit(tuple(range(len(boxes))),frozenset())


def test(M,r,attempts,rows,s):
    mu = MU[r]
    L = {i:floor(mu*weight(i)) for i in ITEMS}
    proposed = {(10,9)} if r==8 else {(8,3),(8,4),(8,5)}
    controls = [(set(),OLD8)] if r==8 else [(set(),set(MENU[9])),({(8,3)},OLD9)]
    fresh = attempts[len(controls):]
    assert 1<=int(s["attempts"])==len(fresh)<=40
    assert fresh[0]["test"]=="first"
    boxes = []
    for j,a in enumerate(attempts):
        x = choice(a["offset"],L)
        menu = pairs(a["menu"])
        assert len(set(menu))==len(menu)<=r and set(menu)<=set(ITEMS)
        if j<len(controls):
            neg,oldmenu = controls[j]
            assert int(a["id"])==j+1 and a["test"]=="old" and set(menu)==oldmenu
            assert all(x[i]==(L[i] if i in neg else 0) for i in ITEMS)
            reply = a["first_against_old"]
            limits = {i:(-L[i],0) if i in proposed else (0,L[i]) for i in menu}
            if reply=="none":
                assert not ambiguity(M,limits)
            else:
                d = list(map(int,reply.split()))
                assert inner(d,M[W])
                assert all(lo<=inner(M[i],d)<=hi for i,(lo,hi) in limits.items())
        else:
            assert int(a["id"])==j+1-len(controls) and not a["first_against_old"]
            if j==len(controls):
                assert all(x[i]==(L[i] if i in proposed else 0) for i in ITEMS)
            else:
                assert a["test"] in ("endpoint","interior")
                if a["test"]=="endpoint":
                    assert all(x[i] in (0,L[i]) for i in ITEMS)
                else:
                    assert exhaustive(L,boxes,True)
                assert all(any(x[i]<lo or x[i]>hi for i,(lo,hi) in B.items()) for B in boxes)
        if not menu:
            assert a is attempts[-1] and rows and not a["box"]
            continue
        box = {i:tuple(map(int,v.split(":"))) for i,v in entries(a["box"]).items()}
        assert box.keys()<=set(menu)
        intervals = {}
        for i in menu:
            l,h = box.get(i,(0,L[i]))
            assert 0<=l<=x[i]<=h<=L[i]
            intervals[i] = (-h,L[i]-l)
        assert not ambiguity(M,intervals)
        boxes += [box,{i:(L[i]-hi,L[i]-lo) for i,(lo,hi) in box.items()}]

    assert int(s["count"])==len(rows)
    assert int(s["no_endpoints"])==int(exhaustive(L,boxes,True))
    if not rows:
        assert not s["start"] and not s["offset"]
        if s["outcome"]=="excluded":
            assert exhaustive(L,boxes,False)
        else:
            assert s["outcome"]=="open" and len(fresh)==40
        return
    assert not attempts[-1]["menu"] and choice(s["offset"],L)==x
    kind = "endpoint" if all(x[i] in (0,L[i]) for i in ITEMS) else "interior"
    assert s["outcome"]==kind
    tables = []
    values = []
    for j,z in enumerate(rows,1):
        assert j==int(z["id"])
        d = list(map(int,z["counts"].split()))
        assert len(d)==len(KEYS)
        E = dict(zip(sorted(LINKS),map(int,z["edges"].split()),strict=True))
        assert all(sum(E[e]*TEMPLATES[e][1][k] for e in E)==v for k,v in zip(KEYS,d))
        y = evaluate(E)
        assert y[W]==int(z["deltaW"])!=0
        assert all(y[i]==inner(M[i],d) for i in ITEMS+[W])
        if mu:
            assert any(100*abs(y[i])>99*mu*weight(i) for i in MENU[r])
        values.append(y)
        tables.append(E)
    assert not covers(r,values,mu,x)
    assert int(s["start"])==max(69,validate(tables))


def main():
    M = calibrate()
    attempts,rows,stats = map(data,("attempts","shifts","coverage"))
    assert all(int(a["budget"]) in (8,9) for a in attempts+rows)
    for r,s in zip((8,9),stats,strict=True):
        assert int(s["budget"])==r
        test(M,r,[a for a in attempts if int(a["budget"])==r],
             [v for v in rows if int(v["budget"])==r],s)
        print("243:",r,s["outcome"],s["count"],"verified examples")


if __name__=="__main__":
    main()
