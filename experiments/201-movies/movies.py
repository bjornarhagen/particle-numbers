"""201. Exact two-time reconstruction in a finite band on a free ring."""
import csv
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import gcd, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent


def record(name,columns,source):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(source)


def settings():
    for m in [*range(1,25),68,69]:
        for p in ([137] if m>=68 else range(1,2*m+5)):
            for a in (1,2,3):
                yield m,a,p


def check_clock(m,a,p):
    s = p//gcd(p,a)
    limit = min(b+s//b for b in range(1,s+1) if s%b==0)
    bad = []
    minres = s
    for d in range(1,2*m):
        for h in range(1,2*m-d+1):
            v = d*h*a//gcd(a,p)%s
            minres = min(minres,v,s-v)
            if not v:
                bad.append((d,h))
    assert (limit>2*m)==(not bad)
    return s,limit,minres,bad


def clocks():
    for m,a,p in settings():
        s,c,r,bad = check_clock(m,a,p)
        assert m<68 or bool(bad)==(m==69)
        yield m,a,p,s,c,r,len(bad),int(not bad)


def factors(m,d,h):
    # Merge repeated modes if d=h.
    for a,b in ((3,1),(1,3)):
        X = Counter()
        for i,r in ((0,2),(d,1)):
            for j,s in ((0,a),(h,b)):
                X[i+j-m] += r*s
        yield X


def intensity(x):
    out = Counter()
    for i,j in product(x,repeat=2):
        out[i-j,i*i-j*j] += x[i]*x[j]
    return out


def difference(X,Y):
    d = intensity(X)
    d.subtract(intensity(Y))
    return {k:v for k,v in d.items() if v}


def aliases():
    for m,a,p in settings():
        cases = check_clock(m,a,p)[-1]
        for d,h in cases if m<=6 else cases[:1]:
            X,Y = factors(m,d,h)
            change = difference(X,Y)
            norm = intensity(X)[0,0]
            assert norm==(62 if d==h else 50)
            assert len(X)==len(Y)==(3 if d==h else 4)
            f = d*d-2*m*d
            assert change=={(sign*d,sign*(f+2*d*i)):v
                            for sign in (-1,1) for i,v in ((0,16),(h,-16))}
            frames = Counter()
            for (angular,t),v in change.items():
                frames[angular,a*t%(2*p)] += v
            assert not any(frames.values())
            yield m,a,p,d,h,len(X),norm,-m,h-m


def minus(x,y):
    return tuple(a-b for a,b in zip(x,y,strict=True))


def gaussian(x,y):
    return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]


def star(x):
    return x[0],-x[1]


def divide(x,y):
    z = gaussian(x,star(y))
    d = gaussian(y,star(y))[0]
    assert d and all(a%d==0 for a in z)
    return z[0]//d,z[1]//d


@cache
def phi(n):
    # Coefficients of the nth cyclotomic polynomial.
    z = [-1]+[0]*(n-1)+[1]
    for d in range(1,n):
        if n%d:
            continue
        divisor = phi(d)
        q = [0]*(len(z)-len(divisor)+1)
        for j in reversed(range(len(q))):
            q[j] = z[j+len(divisor)-1]
            for i,r in enumerate(divisor):
                z[i+j] -= r*q[j]
        assert not any(z)
        z = q
    return tuple(z)


class Phase:
    """Root of unity ζ = exp(2πi/L), i = ζ^(L/4)."""
    def __init__(self,L):
        self.L = L
        self.step = L//4
        f = phi(L)
        self.width = len(f)-1
        self.rows = [[1]+[0]*(self.width-1)]
        for _ in range(L):
            a = self.rows[-1]
            self.rows.append([x-a[-1]*y for x,y in zip([0]+a[:-1],f[:-1],strict=True)])
        assert self.rows[-1]==self.rows[0] and self.step<self.width

    def blend(self,terms):
        # Σ (x + iy) ζ^j
        row = [0]*self.width
        for j,(x,y) in terms:
            for v,k in ((x,j),(y,j+self.step)):
                if v:
                    row = [a+v*b for a,b in zip(row,self.rows[k%self.L],strict=True)]
        return tuple(row)

    def as_pair(self,z):
        x,y = z[0],z[self.step]
        assert z==self.blend([(0,(x,y))])
        return x,y

    def rotate(self,u,t):
        return self.blend((k+t,(v,0)) for k,v in enumerate(u) if v)

    def solve(self,u,t):
        # (ζ^t−1)^{-1} = Σ_{j=0}^{D−1} j ζ^{tj} / D, D = order of ζ^t.
        D = self.L//gcd(self.L,t)
        assert D>1
        q = self.blend((k+t*j,(v*j,0)) for j in range(1,D) for k,v in enumerate(u) if v)
        assert all(x%D==0 for x in q)
        z = tuple(x//D for x in q)
        assert minus(self.rotate(z,t),z)==u
        return self.as_pair(z)


def frame(x,m,b,ring):
    out = {}
    for d in range(1,2*m+1):
        out[d] = ring.blend((j*d*b,gaussian(x[j+d],star(v)))
                            for j,v in x.items() if j+d in x)
    return out


def recover(first,second,b,ring,m):
    T = max(d for d in first if any(first[d]))
    C = ring.as_pair(first[T])
    k, = [j for j in range(-m,m-T+1) if ring.rotate(first[T],j*T*b)==second[T]]
    left,right = {T:C},{0:C}
    for d in reversed(range(1,T)):
        h = T-d
        known = {j:divide(gaussian(left[j+d],right[j]),C) for j in range(1,h)}
        u = minus(first[d],ring.blend((0,q) for q in known.values()))
        v = minus(ring.rotate(second[d],-k*d*b),
                  ring.blend((j*d*b,q) for j,q in known.items()))
        right[h] = ring.solve(minus(v,u),h*d*b)
        left[d] = minus(ring.as_pair(u),right[h])
    j = next(j for j in range(1,T) if any(left[j]))
    den = divide(gaussian(left[j],right[j]),C)
    left[0] = divide(gaussian(left[j],star(left[j])),den)
    assert left[0][0]>0 and left[0][1]==0
    right[T] = divide(gaussian(C,star(C)),left[0])
    return k,left,right


def inversion(m,a,p):
    L = lcm(4,p)
    ring = Phase(L)
    b = -a*L//p
    assert len({j%(4*m+1) for j in range(-2*m,2*m+1)})==4*m+1
    assert len({j%(4*m) for j in range(-2*m,2*m+1)})==4*m
    count = 0
    failed = 0
    for bits in range(1<<(2*m+1)):
        if bits.bit_count()<3:
            continue
        x = {j-m:(1+j%3,j*j%5-2) for j in range(2*m+1) if bits>>j&1}
        count += 1
        k,A,B = recover(frame(x,m,0,ring),frame(x,m,b,ring),b,ring,m)
        T = max(x)-min(x)
        assert min(x)==k and max(A)==max(B)==T
        for j in range(T+1):
            v = x.get(k+j,(0,0))
            if (A[j]!=gaussian(v,star(x[k])) or B[j]!=gaussian(x[k+T],star(v))
                    or gaussian(v,star(v))!=divide(gaussian(A[j],B[j]),A[T])):
                failed += 1
                break
    return count,failed


def controls():
    for m,a,p in ((1,1,3),(2,1,5),(3,1,7),(4,1,11),(3,1,10),(3,3,10)):
        yield "decode",m,a,p,*inversion(m,a,p)
    X,Y = factors(3,2,4)
    assert [X[j] for j in (-3,-1,1,3)]==[6,3,2,1]
    assert [Y[j] for j in (-3,-1,1,3)]==[2,1,6,3]
    for p in (7,8,16):
        for j in ([1] if p==16 else range(p)):
            r = 8*j%p
            r = min(r,p-r)
            assert (r==0)==(p==8 or j==0)
            assert p!=16 or r==8
            yield "frame",3,j,p,r,Q(64,50)
    for a in (1,2,3):
        s,t,r,b = check_clock(3,a,10)
        assert bool(b)==(a==2)
        yield "missed",3,a,10,s,int(not b)
    for label,X,Y in (("single",{-1:1},{1:1}),("double",{-1:2,1:1},{-1:1,1:2})):
        assert not difference(X,Y)
        yield label,1,"","",-1,1
    mixture = sum((intensity({i:1}) for i in (-1,0,1)),Counter())
    assert mixture=={(0,0):3} and intensity({1:1})=={(0,0):1}
    yield "mixed",1,"","",3,1
    prev = 1
    for j in (1,4,8,16,32,64):
        e = Q(1,1<<j)
        D = difference({-1:e,0:2,1:1},{-1:e,0:1,1:2})
        upper = sum(map(abs,D.values()))
        witness = abs(sum((v if d%2==0 else -v) for (d,t),v in D.items()))
        assert witness==upper==4*e
        peak = upper/(5+e*e)
        assert peak<prev
        prev = peak
        yield "epsilon",1,j,"",e,peak


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    record("clocks","M A P reduced minsum residue collisions unique",clocks())
    record("aliases","M A P d h modes norm windingA windingB",aliases())
    record("controls","test M index P first second",controls())
