"""224. Exact evaluation over quadratic fields, interpolation and minor replay."""
import csv
from itertools import combinations, permutations
from math import lcm
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def compare(name,keys,expected):
    rows = list(csv.reader((HERE/(name+".csv")).read_text().splitlines()))
    assert rows.pop(0)==keys.split()
    assert rows==[list(map(str,r)) for r in expected],name
    return len(rows)


def pack(v):
    return ".".join(map(str,v)) or "0"


def gauss(matrix,p):
    a = [r.copy() for r in matrix]
    d = 0
    for i in range(len(a[0])):
        j = next((j for j in range(d,len(a)) if a[j][i]%p),None)
        if j is None:
            continue
        a[d],a[j] = a[j],a[d]
        a[d] = [x*pow(a[d][i],-1,p)%p for x in a[d]]
        for k,row in enumerate(a):
            if d!=k:
                a[k] = [(x-row[i]*y)%p for x,y in zip(row,a[d])]
        d += 1
    return d,a


class Field:
    """a+p*b represents a+b√r over the prime field."""
    def __init__(self,p):
        self.p = p
        r = next(v for v in range(2,p) if pow(v,(p-1)//2,p)!=1)
        pairs = [(i%p,i//p) for i in range(p*p)]
        self.plus = [[(a+c)%p+p*((b+d)%p) for c,d in pairs] for a,b in pairs]
        self.neg = [(-a)%p+p*((-b)%p) for a,b in pairs]
        self.times = [[(a*c+r*b*d)%p+p*((a*d+b*c)%p) for c,d in pairs] for a,b in pairs]
        self.inv = [None]+[row.index(1) for row in self.times[1:]]

    def interpolate(self,points,values):
        add,m,n = self.plus,self.times,self.neg
        def sub(x,y):
            return add[x][n[y]]
        a = list(values)
        # Newton divided differences. Then collect in the monomial basis.
        for j in range(1,len(a)):
            for i in range(len(a)-1,j-1,-1):
                a[i] = m[sub(a[i],a[i-1])][self.inv[sub(points[i],points[i-j])]]
        r = [a[-1]]
        for i in range(len(a)-2,-1,-1):
            r = [add[x][m[n[points[i]]][y]] for x,y in zip([a[i]]+r,r+[0])]
        assert all(v<self.p for v in r)
        return trim(r)


def kernel(p):
    # Solve directly for (A(z)+A(1/z))^−1, in powers of z.
    I = range(p)
    pos = {3,p-1,p-2}
    neg = {(-i)%p for i in pos}
    sym = pos|neg
    a = [[int((i-j)%p in sym) for j in I]+[int(i==0)] for i in I]
    rank,b = gauss(a,p)
    assert rank==p and all(row[:-1]==[int(i==j) for j in I] for i,row in enumerate(b))
    u = [row[-1] for row in b]
    k = [(sum(u[i-j] for j in pos)-sum(u[i-j] for j in neg))%p for i in I]
    return u,k


def sample(field,t,inv,k):
    p = field.p
    I = range(p)
    plus,m,n = field.plus,field.times,field.neg
    def sub(x,y):
        return plus[x][n[y]]
    def total(vals):
        a = 0
        for b in vals:
            a = plus[a][b]
        return a

    powers = {0:1}
    for j in range(1,11):
        powers[j] = m[powers[j-1]][t]
        powers[-j] = field.inv[powers[j]]

    # A direct sum over the three offsets, then divide by the symmetrization.
    J = (3,-1,-2)
    raw = [[0]*p for _ in I]
    for a in J:
        for b in J:
            for c in J:
                i,j = b-a,a-c
                raw[i][j] = plus[raw[i][j]][powers[i+j]]
                raw[-i][-j] = sub(raw[-i][-j],powers[-i-j])
    def diagonal(v,A,i,j):
        return total(m[v[r]][A[i-r][(j+r)%p]] for r in I)
    D0 = [[m[2][diagonal(inv,raw,i,j)] for j in I] for i in I]
    W = total(m[i][total(row)] for i,row in enumerate(D0))
    assert W==total(m[(i+j)%p][powers[i-j]] for i in J for j in J)
    if not W:
        return W,None,None

    D = [[m[field.inv[W]][v] for v in row] for row in D0]
    x = [total(row) for row in D]
    y = [n[total(m[j][v] for j,v in enumerate(row))] for row in D]
    l = [a*i%p for i,a in enumerate(k)]

    def dot(v,a,i):
        return total(m[v[j]][a[i-j]] for j in I)
    def residual(a,b,c):
        # Evaluate the determinants of the 2-by-2 equation by Cramer's rule.
        assert sub(m[b][b],m[a][c])==1
        h11 = [sub(int(i==0),m[b][k[i]]) for i in I]
        h12 = [n[m[a][k[i]]] for i in I]

        h21 = [sub(m[c][k[i]],m[b][l[i]]) for i in I]
        h22 = [sub(plus[int(i==0)][m[b][k[i]]],m[a][l[i]]) for i in I]
        def cross(r,s,g,h):
            return [sub(dot(r,s,i),dot(g,h,i)) for i in I]
        d = cross(h11,h22,h12,h21)
        U = cross(x,h22,h12,y)
        V = cross(h11,y,x,h21)
        assert total(d)==1
        E = [[total((m[a][m[V[i]][V[j]]],m[b][m[V[i]][U[j]]],
                     m[b][m[U[i]][V[j]]],m[c][m[U[i]][U[j]]])) for j in I] for i in I]
        T = [[dot(d,row,j) for j in I] for row in D]
        cols = list(zip(*T))
        out = []
        for i in I:
            for j in I:
                alt = sub(m[U[i]][V[j]],m[V[i]][U[j]])
                out.append(sub(sub(alt,diagonal(k,E,i,j)),dot(d,cols[j],i)))
        assert all(out[p*i+j]==n[out[p*j+i]] for i in I for j in I)
        return out

    # Recover each coefficient by substituting five admissible (a,b,c).
    data = (residual(0,1,0),residual(0,p-1,0),residual(0,1,1),
            residual(1,1,0),residual(p-1,1,0))
    scale = m[powers[10]][m[W][W]]
    half = m[field.inv[2]]
    system = []

    for h,j,s,u,v in zip(*data):
        system.append([m[scale][x] for x in (half[plus[h][j]],half[sub(u,v)],
                       half[sub(h,j)],sub(s,h),sub(half[plus[u][v]],h))])

    # Test the actual normalized product, including the control with a=0 allowed.
    f = total(powers[j] for j in J)
    g = total(powers[-j] for j in J)
    df = total(m[j%p][powers[j]] for j in J)
    dg = total(m[-j%p][powers[-j]] for j in J)
    a,b,c = [m[field.inv[W]][y] for y in (m[2][m[f][g]],
             plus[m[df][g]][m[f][dg]],m[2][m[df][dg]])]
    assert not any(residual(a,b,c))
    assert all(not total(m[z][v] for z,v in zip(row,(1,a,b,c,m[a][a]))) for row in system)
    return W,system,(a,b,c)


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def arithmetic(p):
    def divide(f,g):
        z = [0]*(len(f)+1-len(g))
        a = f.copy()
        for k in reversed(range(len(z))):
            z[k] = a.pop()*pow(g[-1],-1,p)%p
            if z[k]:
                for j,b in enumerate(g[:-1]):
                    a[k+j] = (a[k+j]-z[k]*b)%p
        return z,trim(a)

    def exact(f,g):
        q,r = divide(f,g)
        assert not r
        return q

    def gcd(f,g):
        if not g:
            return [x*pow(f[-1],-1,p)%p for x in f]
        return gcd(g,divide(f,g)[1])

    def determinant(rows):
        # Independent permutation expansion in base 2^48. Store positive
        # and negative parts separately. A coefficient in either part is
        # at most 24 * (21*12)^4, so no carry can move between powers.
        sums = [0,0]
        for perm in permutations(range(len(rows))):
            term = 1
            for row,j in zip(rows,perm):
                term *= row[j]
            sums[sum(a>b for a,b in combinations(perm,2))%2] += term
        assert max(sums)<1<<(48*81)
        vals = [sum(sign*((v>>(48*i))%2**48)
                    for sign,v in zip((1,-1),sums))%p for i in range(81)]
        return trim(vals)
    return exact,gcd,determinant


def modulus(p,d):
    return [p-1]+[0]*(d-1)+[1]

def replay(p,h,L,orders):
    field = Field(p)
    inv,k = kernel(p)
    sensors = []
    bases = []
    controls = []
    for t in range(1,p*p):
        w,system,abc = sample(field,t,inv,k)
        if t<p:
            if not w:
                controls.append((p,"frequency",t,0,"","",""))
            else:
                rank = gauss([row[1:] for row in system],p)[0]
                assert rank==4
                controls.append((p,"frequency",t,w,rank,pack(abc),""))
        if w:
            sensors.append(t)
            bases.append(system)
            if len(sensors)==21:
                break
    assert len(sensors)==21
    entries = {}
    for i,j in combinations(range(p),2):
        index = p*i+j
        entries[index] = []
        for column in range(1,5):
            poly = field.interpolate(sensors,[b[index][column] for b in bases])
            entries[index].append(sum(x<<(48*k) for k,x in enumerate(poly)))

    exact,gcd,minor = arithmetic(p)
    W = [1,2,0,0,p-3,0,p-3,0,0,2,1]
    r = gcd(modulus(p,h),W)
    G = exact(modulus(p,h),r)
    ranks = []
    while len(G)>1:
        selected = []
        uncovered = G
        for _ in range(4):
            for index in entries:
                if index in selected:
                    continue
                rows = [entries[u] for u in selected+[index]]
                det = minor(rows)
                factor = gcd(uncovered,det)
                if len(factor)<len(uncovered):
                    selected.append(index)
                    uncovered = exact(uncovered,factor)
                    break
            else:
                raise AssertionError("no minor covers residual roots")

        next_G = gcd(G,det)
        ranks.append((p,len(G)-1,pack(selected),pack(det),len(next_G)-1,""))
        assert len(next_G)<len(G)
        G = next_G

    # RB=0 modulo t^L−1 iff B is divisible by the quotient.
    Q = exact(modulus(p,L),r)
    def passes(z,q):
        a = list(z)
        for j in range(len(a)-len(q)+1):
            for i in range(1,len(q)):
                a[j+i] = (a[j+i]-a[j]*q[i]*pow(q[0],-1,p))%p
            a[j] = 0
        return not any(a)
    hits = [n for n in range(1<<L) if passes([(n>>j)&1 for j in range(L)],Q)]
    assert hits==[0,2**L-1]
    roots = []
    for d in range(1,h+1):
        if h%d==0:
            n = sum(c for e,c in orders.items() if d%e==0)
            assert len(gcd(r,modulus(p,d)))==n+1
            roots.append((p,h,d,orders.get(d,0),pack(r),L,len(hits)))
    if len(r)>2:
        z = Q+[0]*(L-len(Q))
        assert len(set(z))>1 and passes(z,Q)
        controls.append((p,"weighted","","","",pack(z),1))
    alt = [i%2 for i in range(lcm(L,2))]
    q1 = exact(modulus(p,len(alt)),r)
    assert not passes(alt,q1)
    assert passes(alt,exact(q1,[1,1]))
    controls.extend([(p,"base","","","",pack(alt),0),(p,"extra","","","",pack(alt),1)])
    return ranks,roots,controls


if __name__=="__main__":
    if not __debug__:
        sys.exit("Use Python without -O")
    ranks,roots,checks = [],[],[]
    for case in [(13,3080,14,{1:1,7:2,14:2}),(11,280,10,{1:1,10:2}),(7,40,1,{1:1})]:
        a,b,c = replay(*case)
        ranks.extend(a)
        roots.extend(b)
        checks.extend(c)
    nr = compare("ranks","p before rows determinant after residual",ranks)
    ns = compare("roots","p H order count R length passed",roots)
    nc = compare("controls","p test frequency W rank data supported",checks)
    print(f"224 passed {nr} minor checks, {ns} orders and {nc} controls.")
