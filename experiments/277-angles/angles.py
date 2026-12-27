"""277. Direct integer minor polynomials and exact quadratic comparisons."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, gcd, isqrt, prod


# x=(a+b sqrt(d))/q, leading coefficient A of the minimal polynomial
# when covered by the negative-conjugate bound.
ANGLES = {
    "gold":(1,1,5,2,1), "silver":(1,1,2,1,1), "root":(0,1,2,2,2),
    "near":(8,0,0,5,0), "half":(1,0,0,4,0), "right":(1,0,0,1,0),
    "central":(2,-1,3,1,0), "eighth":(3,-2,2,1,0)
}


def sign(x):
    return (x>0)-(x<0)


def radical(a,b,d):
    if not b or not d:
        return sign(a)
    if a*b>=0:
        return sign(b)
    return sign(a)*sign(a*a-d*b*b)


def compare(v,w):
    # v=(a+b sqrt(d))/q and w may have a different radical.
    a,b,d,q = v
    p,r,e,t = w
    x,y,z = a*t-p*q,b*t,-r*q
    s = radical(x,y,d)
    if not z or not e:
        return s
    if s*z>=0:
        return sign(z)
    return s*radical(x*x+y*y*d-e*z*z,2*x*y,d)


def times(x,y,d):
    a,b = x
    p,q = y
    return a*p+b*q*d,a*q+b*p


def power(x,k,d):
    result = 1,0
    for _ in range(k):
        result = times(result,x,d)
    return result


@lru_cache(maxsize=65536)
def evaluate(name,poly):
    # poly(x)/(1+x)^K in primitive real quadratic coordinates.
    a,b,d,q,A = ANGLES[name]
    x,y = poly[-1],0
    w = 1
    for coefficient in reversed(poly[:-1]):
        w *= q
        x,y = a*x+b*y*d+w*coefficient,a*y+b*x
    r,s = power((q+a,b),len(poly)-1,d)
    u,v = times((x,y),(r,-s),d)
    den = r*r-d*s*s
    assert den
    h = gcd(u,v,den)*sign(den)
    return u//h,v//h,d,den//h


def minor_polynomials(m):
    n = m+1
    matrix = {}
    for j in range(n):
        for r in range(n):
            matrix[r,j] = [(i+j-l,(-1)**(j-l)*comb(m-j,i)*comb(j,l))
                           for i in range(m-j+1) for l in [r-i] if 0<=l<=j]
    previous = {((),()):[1]}
    for k in range(1,n//2+1):
        current = {}
        choices = list(combinations(range(n),k))
        weights = {I:prod(comb(m,i) for i in I) for I in choices}
        K = k*(n-k)
        for I in choices:
            for J in choices:
                h = [0]*(m*k+1)
                for i,j in enumerate(J):
                    small = previous[I[:-1],J[:i]+J[i+1:]]
                    for a,v in matrix[I[-1],j]:
                        v *= (-1)**(k-1+i)
                        for b,w in enumerate(small):
                            h[a+b] += v*w
                current[I,J] = h
                parity = (sum(I)+sum(J))%2
                assert any(h) and not any(h[1-parity::2])
                a = h[parity::2]
                # Divide repeatedly by 1+x, retaining exact integrality.
                for _ in range(k*(k-1)//2):
                    for j in range(1,len(a)):
                        a[j] -= a[j-1]
                    assert a.pop()==0
                assert len(a)==(K-parity)//2+1
                q = [0]*(K+1)
                for j,u in enumerate(a):
                    for i,v in enumerate(a):
                        q[i+j+parity] += u*v
                assert all(v*weights[J]%weights[I]==0 for v in q)
                q = tuple(v*weights[J]//weights[I] for v in q)
                if I==choices[0]:
                    L = sum(J)-sum(I)
                    assert q[L]>0 and q[L]==sum(map(abs,q))
                    if J in (choices[0],choices[-1]):
                        assert q[L]==1
                yield k,(sum(1<<j for j in I),sum(1<<j for j in J)),q
        previous = current


def rank(rows):
    n = len(rows)
    for k in range(n):
        pivot = next((i for i in range(k,n) if rows[i][k]),None)
        if pivot is None:
            return False
        rows[k],rows[pivot] = rows[pivot],rows[k]
        for i in range(k+1,n):
            delta = [a*rows[k][k]-b*rows[i][k] for a,b in zip(rows[i],rows[k])]
            h = gcd(*delta)
            if not h:
                return False
            rows[i] = [v//h for v in delta]
    return True


def witness(p,q,m):
    k = p+q
    I = list(range(k-1))+[k]
    J = list(range(q))+list(range(m-p+1,m+1))
    assert len(J)==k and sum(J)-k*(k-1)//2==p*(m+1-k)
    # Divide column j by (-t)^j, multiply row r by (qt)^r.
    def entry(r,j):
        return sum((-q)**(r-b)*p**b*comb(m-j,b)*comb(j,r-b)
                   for b in range(r+1))
    if m==k:
        assert entry(1,p)==0
    assert not rank([[entry(i,j) for j in J] for i in I])


def bound(name,k,dmin):
    # Use a rational lower enclosure on F. Proving the stronger
    # dmin*floor(F)^K >=1 avoids rounding irrational determinants.
    a,b,d,q,A = ANGLES[name]
    scale = 1<<100
    root = isqrt(d*scale**2)
    lower = Q(a*scale+b*root,q*scale)
    u = Q(isqrt(((b*root-a*scale)*scale)//q),scale)
    f = A*(1+lower)*(1+u)**2
    assert f>8
    if name=="gold":
        assert f<9
    p = f**k
    assert compare(dmin,(p.denominator,0,0,p.numerator))>=0


def distributions(name,m):
    # The first column and either extreme row have binomial weights.
    first = [evaluate(name,tuple(comb(m,j) if i==j else 0 for i in range(m+1)))
             for j in range(m+1)]
    i = 0 if compare(first[0],first[-1])<0 else m
    a,b,d,q = first[i]
    assert radical(a,b,d)>0
    # Scale differences by sqrt(1-a²)/(2a), using a from the plan.
    assert sum(Q(x,y) for x,_,_,y in first)==1
    assert sum(Q(x,y) for _,x,_,y in first)==0
    assert all(radical(x,y,d)>0 for x,y,_,_ in first)
    assert radical(q-(1<<m)*a,-(1<<m)*b,d)>=0
    # Total variation after scaling equals 1-a². Store its square
    # before scaling, namely 4a²(1-a²).
    x,y = times((a,b),(q-a,-b),d)
    h = gcd(4*x,4*y,q*q)
    return f"{4*x//h} {4*y//h} {d} {q*q//h}"


def last(m):
    values = [[comb(m,j)*(1-s*(-1)**j)**2 for j in range(m+1)] for s in (1,-1)]
    assert all(sum(v)==2**(m+1) for v in values)
    assert all(a*b==0 for a,b in zip(*values))
    assert abs(values[0][0]-values[1][0])==4


def integral(m):
    total = Q(0)
    for ell in range(m+1):
        # Expand Rodrigues after shifting from [-1,1] to [0,1].
        value = sum(Q((-1)**(ell-j)*comb(ell,j)*comb(ell+j,j),m+j+1)
                    for j in range(ell+1))
        assert value==Q(factorial(m)**2,factorial(m-ell)*factorial(m+ell+1))
        total += (2*ell+1)*value
    assert total==1
    return value


def scan(m,rows):
    best,zeros = {},{}
    for k,masks,poly in minor_polynomials(m):
        for name in ANGLES:
            key = k,name
            d = evaluate(name,poly)
            assert radical(*d[:3])>=0
            zeros[key] = zeros.get(key,0)+int(d[0]==d[1]==0)
            old = best.get(key)
            score = -1 if old is None else compare(d,old[0])
            if score<0 or (score==0 and masks<old[1]):
                best[key] = d,masks
    least = {}
    for (k,name),(d,masks) in sorted(best.items()):
        K = k*(m+1-k)
        if ANGLES[name][-1]:
            assert not zeros[k,name]
            bound(name,K,d)
        assert compare(d,(1,0,0,1<<K))<=0
        rows.append((m,k,name,zeros[k,name],*masks,*d))
        if name not in least or compare(d,least[name])<0:
            least[name] = d
    def vanishes(name):
        return any(z for (k,label),z in zeros.items() if label==name)
    assert vanishes("half")== (m>=5)
    assert vanishes("right")== (m>=2)
    if m==4:
        assert vanishes("central")
    return least,vanishes("near")


def main():
    rows,controls = [],[]
    def record(key,value,ok=True):
        controls.append((key,value,int(ok)))
    for k in range(2,14):
        for p in range(1,k):
            if gcd(k,p)==1:
                for m in range(k,k+4):
                    witness(p,k-p,m)
                    record(f"zero_{p}_{k-p}_{m}",0)
    for m in range(1,17):
        record(f"lambda_{m}",integral(m))
    wins = []
    for m in range(1,9):
        last(m)
        record(f"gap_{m}",Q(2,2**m))
        for name in ("gold","silver","root"):
            record(f"tv2_{name}_{m}",distributions(name,m))
        least,broken = scan(m,rows)
        record(f"near_{m}",int(broken),not broken)
        rank_gold = min(compare(least["gold"],least[name]) for name in ("silver","root"))
        record(f"gold_{m}",rank_gold,rank_gold>=0)
        if m>1:
            wins.append(compare(least["near"],least["gold"])>0)
        print("277 m",m,"gold score",rank_gold,flush=True)
    record("rational_wins",sum(wins),any(wins))
    for file,names,data in (
        ("minors","m k tilt zeros rows columns a b d q",rows),
        ("controls","test value passed",controls)):
        with open(file+".csv","w",newline="") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(names.split())
            writer.writerows(data)
    print("277 misses",[r[0] for r in controls if not r[-1]])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
