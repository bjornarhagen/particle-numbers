"""238. Validate common adaptive answers and exclusion certificates."""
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


def covers(budget,witnesses,mu,reverse,fixed):
    # Each 1 in a reading's bit field means that this reading alone would
    # detect that witness. Any admissible subset must cover the entire field.
    def mask(i):
        raw = mu*weight(i)
        if fixed:
            return sum(1<<j for j,Y in enumerate(witnesses) if abs(Y[i])>raw)
        offset = (-1 if i in reverse else 1)*floor(raw)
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


def test(M,r,rows,s,c):
    fixed = s["test"]=="fixed"
    mu = Fraction(s["mu"])
    reverse = set(pairs(s["reversed"]))
    assert mu==MU[r]
    assert reverse==({(8,3)} if s["test"]=="reverse" else set())
    expect = r!=9 or s["test"]!="positive"
    assert int(c["predict"])==expect
    assert int(s["count"])==len(rows)
    if s["failure"]:
        chosen = pairs(s["failure"])
        assert len(set(chosen))==len(chosen)<=r and all(i in ITEMS for i in chosen)
        assert not rows and not s["start"] and not s["penalty"]
        assert c["excludes"]=="0" and not c["reduced_error"] and not c["by10000"]
        intervals = {}
        for i in chosen:
            length = floor(mu*weight(i))
            intervals[i] = (-length if fixed or i in reverse else 0,
                            0 if i in reverse else length)
        assert not ambiguity(M,intervals)
        return
    assert c["excludes"]=="1" and rows
    tables = []
    values = []
    for j,z in enumerate(rows,1):
        assert j==int(z["id"])
        d = [int(z[k]) for k in KEYS]
        E = dict(zip(sorted(LINKS),map(int,z["edges"].split()),strict=True))
        assert all(sum(E[e]*TEMPLATES[e][1][k] for e in E)==v for k,v in zip(KEYS,d))
        y = evaluate(E)
        assert y[W]==int(z["deltaW"])!=0
        assert all(y[i]==inner(M[i],d) for i in ITEMS+[W])
        if mu:
            assert any(100*abs(y[i])>99*mu*weight(i) for i in MENU[r])
        values.append(y)
        tables.append(E)
    assert c["reduced_error"]==("1" if mu else "")
    assert not covers(r if r<10 else 55,values,mu,reverse,fixed)
    n = int(s["start"])
    if fixed:
        assert n==max(69,*[validate([t]) for t in tables]) and not s["penalty"]
        assert int(c["by10000"])==int(n<=10000)
    else:
        assert n==max(69,validate(tables)) and not c["by10000"]
        assert Fraction(s["penalty"])==Fraction(1,len(rows)+1)


def main():
    M = calibrate()
    summary = data("coverage")
    controls = data("controls")
    rows = data("shifts")
    keys = {("positive",r) for r in MU}|{("fixed",r) for r in MU if r<10}|{("reverse",9)}

    def tag(row):
        return row["test"],int(row["budget"])

    assert {tag(x) for x in summary}==keys and len(summary)==len(keys)
    assert all(tag(z) in keys for z in rows)
    for s,c in zip(summary,controls,strict=True):
        assert tag(s)==tag(c)
        r = int(s["budget"])
        test(M,r,[v for v in rows if tag(v)==tag(s)],s,c)
    print("238:",len(rows),"signed displacements, all 55 readings verified")
    for s in summary:
        print(" ",s["test"],s["budget"],s["start"] or "failed at "+s["failure"])


if __name__=="__main__":
    main()
