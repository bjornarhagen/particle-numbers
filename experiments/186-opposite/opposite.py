"""Study 186. Project the binary word onto opposite pairs of slots."""
from collections import Counter
import csv
from itertools import product
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent


def write(name,columns,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)


def example(n):
    return [j%n for j in (-2,-1,3)]


def defect(points,n):
    # Repetitions account for integer weights.
    z = Counter()
    for x,y,w in product(points,repeat=3):
        z[(x-w)%n,(y-w)%n] += 1
        z[(w-x)%n,(w-y)%n] -= 1
    return {k:v for k,v in z.items() if v}


def census():
    for n in (10,14):
        wanted = defect(example(n),n)
        opp = {k:-v for k,v in wanted.items()}
        count = 0
        hits = []
        for mask in range(1<<n):
            def shift(j):
                return ((mask|(mask<<n))>>j)&((1<<n)-1)
            if min(shift(j) for j in range(n))!=mask:
                continue
            count += 1
            cells = [i for i in range(n) if mask>>i&1]
            d = defect(cells,n)
            if d in (wanted,opp):
                hits.append((mask,len(cells),1 if d==wanted else -1))
        assert len(hits)==4 and {(m,s) for x,m,s in hits}==set(product((3,n-3),(-1,1)))
        for row in hits:
            yield n,count,*row


def controls():
    def parity(tab):
        return sum((-1)**j*v for (i,j),v in tab.items() if i==1)
    for p in (5,7,11,13,17,19,23,29):
        x = example(2*p)
        D = defect(x,2*p)
        h = sum(1 for t in x if (t+p)%(2*p) in x)
        m = sum(i*i*j*v for (i,j),v in D.items())%p
        assert parity(D)==-2 and m==-324%p!=0
        assert h==2*(p==5)
        if p>5:
            assert all(j!=p for i,j in D)
            u = example(p)
            z = [i for i in range(2*p) if i%p in u or i%2==0]
            assert len(z)==p+3
            assert defect([j%p for j in z],p)==defect(u,p)
            q = parity(defect(z,2*p))
            assert q!=-2
        else:
            q = ""
        yield p,parity(D),h,m,q


def coefficients(d,r):
    row = Counter()
    for i in range(r+1):
        for j in range(d-r+1):
            k = d-i-j
            q = tuple(sorted((i,j,k)))
            if 1 not in q:
                row[q] += (-1)**k*comb(r,i)*comb(d-r,j)
    return [(a,i,j,k) for (i,j,k),a in row.items() if a]


def value(row,Z,p):
    return sum(a*Z[i]*Z[j]*Z[k] for a,i,j,k in row)%p


def forward(p):
    W = [sum(t**j for t in (-2,-1,3))%p for j in range(p)]
    tests = []
    for d in range(3,p,2):
        rows = [coefficients(d,r) for r in range(1,1+d//2)]
        tests.append((d,rows,[value(row,W,p) for row in rows]))
    def search(m,a,b):
        Z = [0]*p
        Z[:5] = [m,0,a,0,b]
        for d,rows,target in tests:
            def residual(j):
                return target[j]-value(rows[j],Z,p)
            if d>=9:
                divisor = -m*Z[3]*(d-2)*(d-7)//2
                Z[d-3] = (residual(2)-residual(0))*pow(divisor,-1,p)%p
            Z[d] = residual(0)*pow(-m*m,-1,p)%p
            assert residual(0)==0
            if d>=9:
                assert residual(2)==0
            if any(residual(i) for i in range(1,len(rows))):
                return None
        return Z
    return search


def cubic(t,i,p):
    z = 1
    for j in range(4):
        if i!=j:
            z = z*(t-j)*pow(i-j,-1,p)%p
    return z


def small():
    for p in (11,13,17,19):
        try_seed = forward(p)
        target = defect(example(p),p)
        vectors = [[-pow(i,p-1-j,p) for j in range(p-4)] for i in range(p)]
        lagrange = [[cubic(i,j,p) for j in range(4)] for i in range(p)]
        def dot(v,w):
            return sum(x*y for x,y in zip(v,w,strict=True))
        trials = moments = tuples = same_count = 0
        hits = []
        for m,a,b in product(range(1,p,2),range(p),range(p)):
            trials += 1
            Z = try_seed(m,a,b)
            if Z is None:
                continue
            moments += 1
            u = [dot(v,Z[:p-4])%p for v in vectors]
            for head in product(range(3),repeat=4):
                q = [head[j]-u[j] for j in range(4)]
                x = list(head)
                for t in range(4,p):
                    z = (u[t]+dot(lagrange[t],q))%p
                    if z>2:
                        break
                    x.append(z)
                else:
                    tuples += 1
                    if sum(x)!=m:
                        continue
                    same_count += 1
                    pts = [t for t,y in enumerate(x) for _ in range(y)]
                    if defect(pts,p)==target:
                        hits.append(pts)
        assert hits==[sorted(example(p))]
        yield p,trials,moments,81*moments,tuples,same_count,len(hits)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    write("small","p seeds moments completions ternary mass exact",small())
    write("controls","p parity opposite cubic lift",controls())
    write("census","n classes mask marks sign",census())
