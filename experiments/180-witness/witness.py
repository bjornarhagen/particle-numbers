"""Study 180. Exact formal cumulants of the closest prime pair."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from math import comb, factorial, gcd, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
A,B,C,V = 1,32,1024,32768  # Exponents of a,b,c,V^2 at fixed weight.


def save(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


class Polynomial:
    """Sparse rational coefficients with a common denominator."""
    def __init__(self,p,d=1):
        q = {k:a for k,a in p.items() if a}
        g = gcd(d,*q.values())
        self.p = {k:v//g for k,v in q.items()}
        self.d = d//g

    def __mul__(self,r):
        if not isinstance(r,Polynomial):
            return Polynomial({k:v*r.numerator for k,v in self.p.items()},self.d*r.denominator)
        t = defaultdict(int)
        for a,b in self.p.items():
            for c,d in r.p.items():
                t[a+c] += b*d
        return Polynomial(t,self.d*r.d)

    __rmul__ = __mul__

    def component(self,i):
        return Polynomial({k%V:a for k,a in self.p.items() if k//V==i},self.d)


def plus(*terms):
    d = lcm(*(p.d for p in terms))
    q = defaultdict(int)
    for p in terms:
        m = d//p.d
        for k,v in p.p.items():
            q[k] += m*v
    return Polynomial(q,d)


ONE = Polynomial({0:1})


def from_coeffs(vals):
    d = lcm(*(v.denominator for v in vals))
    return Polynomial({i*V:int(v*d) for i,v in enumerate(vals)},d)


def basis(r):
    n = [F(comb(r-j,2*j),2*j+1) for j in range(r//3+1)]
    l = [F(r*comb(r-j,2*j),r-j) for j in range(r//3+1)] if r else [F(1)]
    return n,l


def convolution(X,Y,d):
    return [plus(*(X[i]*Y[j-i] for i in range(j+1))) for j in range(d+1)]


def target(D):
    # Log of the normalized exponential moment series.
    t = [F((-2)**k+(-1)**k+3**k,3*factorial(k)) for k in range(2*D+4)]
    b = [F(0)]
    for k in range(1,len(t)):
        b.append(t[k]-sum((i*b[i]*t[k-i] for i in range(1,k)),F(0))/k)
    assert b[3]==1
    W = [b[2*r+3]*F(2*r+3,3)*from_coeffs(basis(r)[0]) for r in range(D+1)]
    square = convolution(W,W,D)
    H = list(W)
    for j in range(1,D//3+1):
        W = convolution(W,square,D-3*j)
        factor = Polynomial({V*j:9**j},factorial(2*j+1))
        for i,v in enumerate(W):
            H[i+3*j] = plus(H[i+3*j],factor*v)
    # Take log H by differentiating H = exp(log H).
    f = [plus()]
    for k in range(1,D+1):
        f.append(plus(H[k],*(F(-i,k)*f[i]*H[k-i] for i in range(1,k))))
    return f


def unpack(t):
    return t%32,t//32%32,t//1024


def weight(t):
    i,j,k = unpack(t)
    return i+2*j+3*k


def strip(n,limit):
    assert n
    for d in range(2,limit+1):
        while n%d==0:
            n //= d
    return n


def equations(D):
    f = target(D)
    expo = [[ONE] for _ in range(D//3+1)]
    factors = [Polynomial({V*j+k*C:(-9)**j*comb(2*j,j)*comb(j,k) for k in range(j+1)},
                          4**j*(2*j+1)) for j in range(D//3+1)]
    rows = []
    for r in range(1,D+1):
        def exponential(j):
            return F(2*j+1,r)*plus(*(i*f[i]*expo[j][r-i] for i in range(1,r+1)))
        trial = exponential(0)
        value = plus(trial,*(factors[j]*expo[j][r-3*j] for j in range(1,r//3+1)))
        N,L = basis(r)
        v = value.component(0)
        if r<=2:
            u = Polynomial({(A,B)[r-1]:1})
        else:
            u = (1/(L[1]-N[1]))*plus(value.component(1),-N[1]*v)
        v = plus(v,-1*u)
        for i in range(2,len(N)):
            q = plus(value.component(i),-N[i]*v,-L[i]*u)
            assert 0 not in q.p and strip(q.d,2*r+3)==1
            assert all(weight(t)<=r for t in q.p)
            if q.p:
                rows.append((r,q.p))
        adjustment = -1*u*from_coeffs(L)
        f[r] = plus(f[r],adjustment)
        expo[0].append(plus(trial,adjustment))
        for j in range(1,(D-r)//3+1):
            expo[j].append(exponential(j))
    return rows


def monomials(D):
    return sorted((a+b*B+c*C for a in range(D+1) for b in range((D-a)//2+1)
                   for c in range((D-a-2*b)//3+1)),key=lambda t:(weight(t),t))


def matrix(E,D):
    terms = monomials(D)
    return [{t+v:y for v,y in row.items()} for r,row in E for t in terms
            if r+weight(t)<=D]


def rank(rows,D,p=1009,order=None):
    variables = monomials(D)[1:]
    pivots = {}
    chosen = []
    def reduce(row):
        y = [row.get(v,0)%p for v in variables]
        for i,v in enumerate(y):
            u = v%p
            if not u:
                continue
            if i not in pivots:
                h = pow(u,-1,p)
                return i,[(j,n*h%p) for j,n in enumerate(y) if n%p]
            for j,w in pivots[i]:
                y[j] -= u*w
        return None
    for j in (range(len(rows)) if order is None else order):
        item = reduce(rows[j])
        if item is not None:
            i,row = item
            pivots[i] = row
            chosen.append(j)
    forced = ["".join(str(int(reduce({j*v:1}) is None)) for v in (A,B,C)) for j in range(1,4)]
    return chosen,[variables[i] for i in pivots],forced


def combinations_for(rows,chosen,cols,power=1):
    # Solve the square minor on three right-hand sides at once. A
    # successful certificate must then check against all other columns.
    targets = [power*v for v in (A,B,C)]
    aug = [[F(rows[j].get(k,0)) for j in chosen]+[F(k==v) for v in targets] for k in cols]
    n = len(aug)
    for i in range(n):
        pivot = next(j for j in range(i,n) if aug[j][i])
        aug[i],aug[pivot] = aug[pivot],aug[i]
        base = aug[i]
        base = aug[i] = [v/base[i] for v in base]
        for j,row in enumerate(aug):
            if i!=j and row[i]:
                aug[j] = [v-row[i]*w for v,w in zip(row,base,strict=True)]
    den = lcm(*(v.denominator for row in aug for v in row[n:]))
    terms = [(j,*(int(v*den) for v in row[n:])) for j,row in zip(chosen,aug,strict=True)
             if any(row[n:])]
    for t,goal in enumerate(targets,1):
        total = defaultdict(int)
        for record in terms:
            for k,v in rows[record[0]].items():
                total[k] += v*record[t]
        if {k:v for k,v in total.items() if v}!={goal:den}:
            return None,[]
    return den,terms


def rank_tests(E):
    results = []
    for D in range(12,19):
        rows = matrix(E,D)
        chosen,cols,forced = rank(rows,D)
        null = {t:(-1)**a*F(-1,2)**b*F(1,9)**c
                for t in monomials(D) if weight(t)==D for a,b,c in [unpack(t)]}
        assert null and all(sum(null.get(k,0)*v for k,v in row.items())==0 for row in rows)
        results.append((D,len(rows),len(monomials(D))-1,len(chosen),*forced))
        if D==12:
            assert results[-1][1:3]==(79,101)
            assert forced[0]=="111"
            den,terms = combinations_for(rows,chosen,cols)
            assert den and strip(den,2*D+3)==1
            save("certificate","D row denominator a b c",[(D,j,den,*v) for j,*v in terms])
    save("rank","D rows columns rank units squares cubes",results)


def direct(E,p=23):
    eq = [row for r,row in E if 2*r+3<p]
    solutions = []
    def zero(a,b,c,row):
        return not sum(u*a**i*b**j*c**k
                       for t,u in row.items() for i,j,k in [unpack(t)])%p
    possibilities = {(pow(3*pow(m,-1,p),6,p)-1)%p for m in range(1,p)}
    for c in sorted(possibilities):
        for a in range(p):
            for b in range(p):
                if all(zero(a,b,c,row) for row in eq):
                    solutions.append((a,b,c))
    save("primes","p equations tested a b c",[(p,len(eq),p*p*len(possibilities),*s) for s in solutions])
    assert solutions==[(0,0,0)]


def canonical(u,n):
    full = (1<<n)-1
    double = u|(u<<n)
    return min((double>>j)&full for j in range(n))


def defect(u,n,indices):
    full = (1<<n)-1
    shifts = [((u|(u<<n))>>(n-j))&full for j in range(n)]
    for i,j in indices:
        yield (u&shifts[i]&shifts[j]).bit_count()-(u&shifts[-i]&shifts[-j]).bit_count()


def controls():
    data = []
    for p in [7,11,13,17,19,15]:
        witness = 1+(1<<(p//3-1))+(1<<(2*p//3-1))
        keys = [(i,j) for i in range(p) for j in range(p)]
        delta = dict(zip(keys,defect(witness,p,keys),strict=True))
        keys.sort(key=lambda z:abs(delta[z]),reverse=True)
        assert delta[keys[0]] in (-1,1)
        def test(x):
            values = defect(x,p,keys)
            sign = next(values)*delta[keys[0]]
            return sign if sign and all(v==sign*delta[k] for v,k in zip(values,keys[1:])) else 0
        hits = []
        count = 0
        for x in ([4757,4773] if p==15 else range(1<<p)):
            if canonical(x,p)!=x:
                continue
            count += 1
            s = test(x)
            if s:
                hits.append((x,s))
        if p==15:
            assert count==2 and {s for x,s in hits}=={-1,1}
            assert all(gcd(x.bit_count(),p)==3 for x,s in hits)
        else:
            mirror = sum(1<<(-j%p) for j in range(p) if witness>>j&1)
            expected = {canonical(x,p) for k in [witness,mirror] for x in (k,k^((1<<p)-1))}
            assert len(expected)==4 and {x for x,s in hits}==expected
        data.extend((p,count,x,x.bit_count(),s,gcd(p,x.bit_count())) for x,s in hits)
    assert all(gcd(factorial(3),p)>1 for p in (2,3))
    save("controls","n classes mask marks sign gcd",data)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    equations18 = equations(18)
    rank_tests(equations18)
    direct(equations18)
    controls()
