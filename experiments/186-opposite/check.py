"""Independent check for 186 using homogeneous polynomials on lines modulo p."""
from collections import Counter
import csv
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def read(name,columns):
    with (HERE/(name+".csv")).open() as stream:
        fields = csv.reader(stream)
        assert next(fields)==columns.split()
        return [tuple(int(i) if i else None for i in row) for row in fields]


def table(n,occupied):
    a = Counter(occupied)
    def count(x,y):
        return sum(q*a[(j+x)%n]*a[(j+y)%n] for j,q in a.items())
    return [[count(x,y)-count(-x,-y) for y in range(n)] for x in range(n)]


def controls():
    rows = []
    for p in (5,7,11,13,17,19,23,29):
        A = (2*p-2,2*p-1,3)
        d = table(2*p,A)
        pairs = sum((i+p)%(2*p) in A for i in A)
        if not pairs:
            assert all(row[p]==0 for row in d)
        third = sum(x*x*y*r for x,row in enumerate(d) for y,r in enumerate(row))%p
        def parity(X):
            v = sum((-1)**i for i in X)
            return 2*v*sum((-1)**i for i in X if (i+1)%(2*p) in X)
        false = None
        if p!=5:
            X = list(range(0,2*p,2))
            X += [x if x%2 else x+p for x in (p-2,p-1,3)]
            assert table(p,[q%p for q in X])==table(p,[q%p for q in A])
            false = parity(X)
            assert false!=-2
        assert third==(-324)%p and parity(A)==-2 and pairs==2*(p==5)
        rows.append((p,-2,pairs,third,false))
    assert read("controls","p parity opposite cubic lift")==rows


def census():
    records = []
    for n in (10,14):
        canon = set()
        for k in range(n+1):
            for positions in combinations(range(n),k):
                key = min(sum(1<<((x-t)%n) for x in positions) for t in range(n))
                canon.add(key)
        A = (n-2,n-1,3)
        expected = table(n,A)
        reverse = table(n,tuple(-i%n for i in A))
        hits = []
        for x in sorted(canon):
            sites = [j for j in range(n) if x>>j&1]
            result = table(n,sites)
            if result in (expected,reverse):
                hits.append((n,len(canon),x,len(sites),1 if result==expected else -1))
        assert len(hits)==4
        records.extend(hits)
    assert read("census","n classes mask marks sign")==records


def equations(p):
    # Use the homogeneous term of degree d in the characteristic
    # product at (s,1,-1-s), evaluated on every line in the field.
    # The unknowns z[j] are averages times m divided by j!.
    A = (-2,-1,3)
    for d in range(3,p,2):
        triples = [(i,j,d-i-j) for i in range(d+1) for j in range(i,d-i+1)
                   if d-i-j>=j and 1 not in (i,j,d-i-j)]
        coeff = []
        for s in range(p):
            q = (s,1,-1-s)
            def entry(t):
                return sum(s**i*q[2]**k for i,j,k in set(permutations(t)))%p
            f = sum(pow(s*(x-z)+y-z,d,p) for x,y,z in product(A,repeat=3))
            expected = f*pow(factorial(d),-1,p)%p
            lead = entry((0,0,d))
            other = entry((0,3,d-3)) if d>=9 else 0
            terms = [(k,*t) for t in triples if (k:=entry(t))]
            coeff.append((lead,other,expected,terms))
        a = next(k for k,t in enumerate(coeff) if t[0])
        b = next((k for k,t in enumerate(coeff)
                  if (t[1]*coeff[a][0]-t[0]*coeff[a][1])%p),None)
        assert (b is None)==(d<9)
        yield d,coeff,a,b


def recover(p,systems):
    for m,i,j in product(range(1,p,2),range(p),range(p)):
        z = [0]*p
        z[0],z[2],z[4] = m,i,j
        for d,coeff,a,b in systems:
            def diff(t):
                return (t[2]-sum(v*z[r]*z[s]*z[w] for v,r,s,w in t[3]))%p
            h,k = coeff[a][:2]
            if b is not None:
                l,v = coeff[b][:2]
                z[d-3] = (h*diff(coeff[b])-l*diff(coeff[a]))*pow((h*v-k*l)*m*z[3],-1,p)%p
            z[d] = diff(coeff[a])*pow(h*m*m,-1,p)%p
            if any(diff(t) for t in coeff):
                break
        else:
            yield [factorial(i)*z[i]%p for i in range(p-4)]


def inverse(p):
    k = p-4
    matrix = [[pow(t,j,p) for t in range(4,p)]+[int(t==j) for t in range(k)]
              for j in range(k)]
    for j in range(k):
        i = next(i for i,row in enumerate(matrix) if i>=j and row[j])
        matrix[i],matrix[j] = matrix[j],matrix[i]
        a = pow(matrix[j][j],-1,p)
        matrix[j] = [(v*a)%p for v in matrix[j]]
        for i,row in enumerate(matrix):
            if i!=j:
                matrix[i] = [(v-row[j]*u)%p for v,u in zip(row,matrix[j],strict=True)]
    return [row[k:] for row in matrix]


def dot(v,w,p):
    return sum(x*y for x,y in zip(v,w,strict=True))%p


def small(p):
    A = (3,p-2,p-1)
    goal = table(p,A)
    accepted = []
    inv = inverse(p)
    heads = []
    for h in product(range(3),repeat=4):
        b = [sum(v*j**i for j,v in enumerate(h))%p for i in range(p-4)]
        heads.append((h,[dot(row,b,p) for row in inv]))
    count = ternary = mass = 0
    for moments in recover(p,list(equations(p))):
        count += 1
        rhs = [dot(row,moments,p) for row in inv]
        for head,b in heads:
            values = list(head)
            for u,v in zip(rhs,b,strict=True):
                if (u-v)%p>2:
                    break
                values.append((u-v)%p)
            else:
                ternary += 1
                if sum(values)!=moments[0]:
                    continue
                mass += 1
                X = tuple(j for j,v in enumerate(values) for t in range(v))
                if table(p,X)==goal:
                    accepted.append(X)
    assert accepted==[A]
    return p,(p//2)*p*p,count,len(heads)*count,ternary,mass,len(accepted)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    controls()
    census()
    rows = [small(p) for p in (11,13,17,19)]
    assert read("small","p seeds moments completions ternary mass exact")==rows
    if "--details" in sys.argv:
        print("186 checked",sum(r[1] for r in rows),"moment choices and",
              sum(r[3] for r in rows),"ternary completions")
    print("186 verified")
