"""197. Independent rational checks using log derivatives and forward sinh."""
import csv
from fractions import Fraction
from itertools import product
from math import factorial, gcd
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
DIRECTIONS = ((1,1,-2),(1,2,-3),(1,3,-4))


def check(name,columns,rows):
    with (HERE/(name+".csv")).open() as stream:
        it = csv.reader(stream)
        assert next(it)==columns.split()
        for a,b in zip(it,rows,strict=True):
            assert a==list(map(str,b)),(a,b)


def check_den(k):
    for i in range(2,20):
        while k and k%i==0:
            k //= i
    return k


def exact(x):
    assert check_den(x.denominator)==1
    return Fraction(x)


def log_derivative():
    # Ordinary series coefficients of M′/M by a triangular solve.
    M = [Fraction((-2)**i+(-1)**i+3**i,3*factorial(i)) for i in range(22)]
    L = []
    for k in range(21):
        L.append(exact((k+1)*M[k+1]-sum(L[i]*M[k-i] for i in range(k))))
    return {k:v for k,v in enumerate(L) if k%2==0 and v}


def mul(a,b):
    y = {}
    for i,u in a.items():
        for j,v in b.items():
            if i+j<=24:
                y[i+j] = y.get(i+j,0)+u*v
    return {k:exact(v) for k,v in y.items() if v}


def unit(a,k):
    return {i:exact(z*k) for i,z in a.items() if z*k}


def add(*args):
    y = {}
    for a in args:
        for j,v in a.items():
            y[j] = y.get(j,0)+v
    return {k:exact(v) for k,v in y.items() if v}


def power(a,n):
    y = {0:Fraction(1)}
    for i in range(n):
        y = mul(y,a)
    return y


def local(U):
    # J = U′/(2U) is Laurent of order −1.
    d = {k-1:v*k for k,v in U.items()}
    dd = {k-1:v*k for k,v in d.items()}
    J = {}
    for k in range(-1,6,2):
        J[k] = exact((d[k+2]/2-mul(U,J).get(k+2,0))/U[2])
    assert J[-1]==1 and J[1]==U[4]/3
    Q = add({0:-2},unit(U,-J[1]),unit(mul(d,J),Fraction(1,2)),
            unit(dd,Fraction(-1,6)),unit(power(U,3),Fraction(1,3)))
    return mul(unit(U,12),Q)


def recover(R):
    # R = sinh²(sqrt(C) t³ Z), through degree 18.
    assert min(R)==6
    C = R[6]
    Z = {0:Fraction(1)}
    for i in range(2,13,2):
        a = mul({6:C},mul(Z,Z))
        lower = add(a,unit(mul(a,a),Fraction(1,3)),unit(power(a,3),Fraction(2,45)))
        Z[i] = exact((R[i+6]-lower.get(i+6,0))/(2*C))
    return Z


def direction(U,vec):
    f = {j+1:exact(v*sum(k**(j+1) for k in vec)/(j+1)) for j,v in U.items()}
    # The numerator uses cosh(2O)−1. No term above O^8 contributes.
    numerator = add(*(unit(power(f,j),Fraction(3*2**(j-1),factorial(j)))
                      for j in (2,4,6,8)))
    denominator = {0:Fraction(1)}
    for k in vec:
        denominator = mul(denominator,{j:exact(v*k**j) for j,v in U.items()})
    assert min(numerator)==min(denominator)==6
    residual = add(numerator,unit(denominator,-1))
    R = {}
    for j in range(0,19,2):
        R[j] = exact(residual.get(j+6,0)/denominator[6])
        residual = add(residual,mul({j:-R[j]},denominator))
    assert not residual and all(R[k]==0 for k in (0,2,4))
    del R[0],R[2],R[4]
    v = vec[0]*vec[1]*vec[2]
    w0 = exact(R[6]/v**2)
    assert w0==Fraction(-5,12)
    # Counterfactual odd series with unit coefficients.
    s = {j:Fraction(sum(k**j for k in vec)) for j in range(3,16,2)}
    negative = add(*(unit(power(s,j),Fraction(2**(j-1),factorial(j)))
                     for j in (2,4,6)))
    return w0,recover(R),recover(negative)


def proofs():
    U = log_derivative()
    a = local(U)
    assert {i:y for i,y in a.items() if i<=8}=={8:-45}
    rows = [("slope",k,"","",U.get(k,0),a.get(k,0)) for k in range(9)]
    Z,control = {},{}
    for j,v in enumerate(DIRECTIONS,1):
        w0,Z[j],control[j] = direction(U,v)
        rows.append(("leading",0,j,"",w0,exact(1/w0)))
    minors = []
    g = 0
    for j in range(7):
        P = {}
        for k,(x,y,z) in enumerate(DIRECTIONS,1):
            m = 2*j+3
            P[k] = exact(Fraction(x**m+y**m+z**m,x*y*z))
            assert P[k]==3*control[k][2*j]
            rows.append(("ray",j,k,"",Z[k][2*j],P[k]))
        if j<3:
            continue
        for i,k in ((1,2),(1,3),(2,3)):
            def det(W):
                return exact(W[i][2*j]*P[k]-P[i]*W[k][2*j])
            d = det(Z)
            assert det(control)==0
            rows.append(("minor",j,i,k,d,0))
            g = gcd(g,abs(d.numerator))
            minors.append(d)
    rows.append(("gcd","","","",g,check_den(g)))
    return rows,minors,check_den(g),a[8]


def small(minors,a):
    for p in range(5,44):
        if any(p%i==0 for i in range(2,p)):
            continue
        cubes = list(pow(i,3,p) for i in range(p)).count(81%p)
        roots = "" if p==5 else list(pow(i,2,p) for i in range(p)).count(-5*pow(12,-1,p)%p)
        nonzero = sum(bool(int(x.numerator)*pow(x.denominator,-1,p)%p) for x in minors) if p>=23 else ""
        obs = a.numerator*pow(a.denominator,-1,p)%p if p>=13 else ""
        yield p,int(p>=23),int(p>=23),int(p>=13),cubes,roots,nonzero,obs


def odd_even(p):
    n = p*p
    # (1+t)^k as a Pascal row modulo p.
    H = [[1]]
    for j in range(n):
        b = H[-1]
        H.append([1]+[(i+k)%p for i,k in zip(b,b[1:])]+[1])
    for d in range(4,n-2,2):
        if d<p-4 and d!=4:
            continue
        y = H[d+1][:]
        for i in (0,1,d,d+1):
            y[i] += 1
        misses = sum((2*a-(d+3)*b)%p!=0 for a,b in zip(H[d+3][1:-1],y,strict=True))
        good = misses==0 and d%p!=p-3
        assert good==(d in (4,p-1))
        yield "orders",p,n,d,misses,int(good)


def patterns(p,n):
    # Exact word comparison by bit shifts.
    A = (0,n//3-1,2*n//3-1)
    B = [(3*u+3)%n for u in A]
    assert sorted(B)==[3,n-2,n-1]
    M = (1<<n)-1
    X = sum(1<<i for i in B)

    def shift(x,k):
        j = k%n
        return ((x>>j)|(x<<(n-j)))&M

    def delta(x,i,j):
        return ((x&shift(x,i)&shift(x,j)).bit_count()
                -(x&shift(x,-i)&shift(x,-j)).bit_count())

    pairs = {(s*(b-a)%n,s*(c-a)%n) for a,b,c in product(B,repeat=3) for s in (1,-1)}
    assert (0,7) not in pairs
    pairs.add((0,7))
    total = 0
    for i,j in pairs:
        count = delta(X,i,j)
        assert count==delta(shift(X,-p),i,j)==-delta(M^X,i,j)
        total += abs(count)
    assert total>0
    yield "patterns",p,n,len(pairs),total,1
    # Expand sum z^k at z=1+t. The coefficient of t^j is
    # binomial(n,j+1), reduced by the identity (1+t)^p=1+t^p.
    c = 1
    for k in range(1,p):
        c *= (p-k+1)
        c //= k
        assert c%p==0
    m = 1
    while m<n:
        m *= p
    assert m==n
    yield "offset",p,n,m-1,n,1


def controls():
    for p in (23,29):
        yield from odd_even(p)
        for n in (p**2,p**3):
            yield from patterns(p,n)


def main():
    rows,minors,rest,a = proofs()
    check("obstructions","kind degree ray1 ray2 value second",rows)
    check("small","p cert directions local beta square minors obstruction",small(minors,a))
    check("controls","kind p n a b c",controls())
    if "--details" in sys.argv:
        print(f"{len(minors)} direction minors, residual gcd {rest}, local coefficient {a}")
        print("Prime-square order tests and square/cube controls passed.")
    print("197 verified")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    main()
