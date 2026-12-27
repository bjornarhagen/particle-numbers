"""Independent polynomial and finite checks for the six-mark optimum."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
N = 27
K = 18
A = (4333841, 4334097)
B = (2244897, 2245129)
P = 16557415529528220299
S = 1 << 64
LIMIT = Q(27, 10**7)


def read(name):
    with (HERE / (name+".csv")).open() as f:
        yield from csv.DictReader(f)


def rotations(x):
    return [((x | x << N) >> j) % (1 << N) for j in range(N)]


def necklaces():
    # Ordered positive gaps. Keep each cyclic list once, then match the
    # numbering convention by taking the least integer rotation.
    masks = []
    covered = 0
    for tail in combinations(range(1,N),5):
        points = (0,)+tail
        gaps = tuple(j-i for i,j in zip(points,tail+(N,)))
        if any(gaps[i:]+gaps[:i] < gaps for i in range(1,6)):
            continue
        x = sum(1 << i for i in points)
        orbit = rotations(x)
        masks.append(min(orbit))
        covered += len(set(orbit))
    assert covered == comb(N,6) and len(masks) == len(set(masks)) == 10966
    return sorted(masks)


def finite_check():
    rings = necklaces()
    # Rebuild the scaled sum V_t = S^(3t−3) P_t at r=P/S using
    # the pair and triple endpoint formula, independent of the driver.
    prev = [0]*len(rings)
    cur = [6]*len(rings)
    rot = list(map(rotations,rings))
    gain = P**3+S**3
    offset = (P*S)**3
    likely = [(1 << len(rings)) - (2 << i) for i in range(len(rings))]
    for w in range(1,K):
        a = [P**(w-i)*S**i for i in range(w+1)]
        denominator = N*sum(a)**3
        factor = 3*(P*S)**w
        residual = []
        for i,r in enumerate(rot):
            pair = r[0] & r[w]
            edges = pair.bit_count()*(a[0]+a[-1])
            edges += 2*sum(a[j]*(pair&r[j]).bit_count() for j in range(1,w))
            residual.append(factor*edges+gain*cur[i]-offset*prev[i])
        prev,cur = cur,residual

        # Distance <= LIMIT forces equal or neighboring bin indices
        # in every coordinate. Keep the strict upper triangle only.
        width = LIMIT*denominator
        bins = defaultdict(int)
        index = [z*width.denominator//width.numerator for z in cur]
        for i,v in enumerate(index):
            bins[v] |= 1 << i
        for i,v in enumerate(index):
            likely[i] &= bins[v] | bins.get(v-1,0) | bins.get(v+1,0)
    candidates = set()
    for i,c in enumerate(likely):
        while c:
            bit = c & -c
            candidates.add((rings[i],rings[bit.bit_length()-1]))
            c -= bit
    assert A in candidates and B in candidates
    for x,y in candidates - {A,B}:
        # A shared or neighboring bin is necessary, but may not suffice.
        # Verify any such extra pair directly from its integer polynomials.
        r = Q(P,S)
        assert any(abs(at(subtract(raw(x,t),raw(y,t)),r)) >
                   LIMIT*N*at(cube([1]*t),r) for t in range(1,K+1))
    return candidates


def product(a,b):
    v = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                v[i+j] += x*y
    return v


def subtract(a,b):
    v = [0]*max(len(a),len(b))
    for i,x in enumerate(a):
        v[i] = x
    for j,y in enumerate(b):
        v[j] -= y
    while len(v)>1 and not v[-1]:
        v.pop()
    return v


def cube(a):
    return product(product(a,a),a)


def derivative(a):
    return [i*x for i,x in enumerate(a) if i]


def at(a,x):
    v = 0
    for c in reversed(a):
        v = v*x+c
    return v


def raw(x,t):
    coeff = Counter()
    for start in range(N):
        taps = [j for j in range(t) if x >> ((start-j)%N) & 1]
        coeff.update(i+j+k for i in taps for j in taps for k in taps)
    return [coeff[i] for i in range(3*t-2)]


def positive(poly):
    # The coefficient of u^k after multiplication by (100+100u)^m
    # and substitution x=(88+90u)/(100+100u). All coefficients
    # positive implies positivity on the full closed interval.
    m = len(poly)-1
    weights = [100**(m-i)*v for i,v in enumerate(poly)]
    for k in range(m+1):
        term = 0
        for i,v in enumerate(weights):
            if v:
                term += v*sum(comb(i,j)*88**(i-j)*90**j*comb(m-i,k-j)
                              for j in range(max(0,k+i-m),min(k,i)+1))
        assert term>0


def envelope():
    def diff(pair,t):
        x,y = pair
        return subtract(raw(x,t),raw(y,t))
    for t in range(1,K):
        assert diff(A,t) == [0]
    for t in range(1,13):
        assert diff(B,t) == [0]
    g = diff(A[::-1],K)
    r = [-v for v in diff(B,13)]
    assert g == [0]*25+[6,-6]
    assert r == [0]*15+[-6,6,0,0,6,0,-6]
    den = {t:cube([1]*t) for t in range(13,K+1)}
    def above(poly,t):
        return subtract(product(r,den[t]),product(poly,den[13]))
    positive(r)
    positive(subtract(product(derivative(r),den[13]),product(r,derivative(den[13]))))
    for t in range(14,K+1):
        p = diff(B,t)
        positive(above(p,t))
        positive(above([-v for v in p],t))
    L,U = Q(P,S),Q(P+1,S)
    a,b = Q(88,100),Q(90,100)
    assert a<L<U<b
    f = [25,-29]+[0]*16+[29,-25]
    assert at(f,a)>0>at(f,L) and at(f,Q(1))==0 and at(derivative(f),Q(1))==18
    assert derivative(derivative(f)) == [0]*16+[18*493,-18*475]
    # The active branches cross between consecutive dyadics.
    crossing = above(g,18)
    assert at(crossing,L)<0<at(crossing,U)
    def gap(x):
        return at(g,x)/(N*at(den[18],x))
    assert max(gap(a),gap(b))<gap(U)<gap(L)<LIMIT-102*(U-L)/L
    return L,U,gap(U),gap(L)


def triple_factor():
    # Index the three exponents by the digits of one integer in base 32.
    # Total degree 27 prevents carries when multiplying these factors.
    x,y = B
    a,b = rotations(x),rotations(y)
    assert all((x & u).bit_count() == (y & v).bit_count() for u,v in zip(a,b))
    observed = {}
    for j,w in combinations(range(1,N),2):
        c = (x & a[j] & a[w]).bit_count() - (y & b[j] & b[w]).bit_count()
        if c:
            observed[j,w-j,N-w] = c
    target = {3*(1+32+1024):1}
    for j,k in ((1,32),(32,1024),(1024,1)):
        for factor in ({j:1,k:-1},{5*j:1,j+4*k:-1,5*k:-1}):
            acc = Counter()
            for u,m in target.items():
                for v,d in factor.items():
                    acc[u+v] += m*d
            target = {v:d for v,d in acc.items() if d}
    assert len(observed)==60 and target == {
        i+32*j+1024*k:v for (i,j,k),v in observed.items()}
    return observed


def verify(details):
    observed = triple_factor()
    for row,((i,j,k),d) in zip(read("terms"),sorted(observed.items()),strict=True):
        assert list(row) == ["u","v","s","delta"]
        assert tuple(map(int,row.values())) == (i,j,k,d)
    L,U,lower,upper = envelope()
    for record,name in zip(read("intervals"),("blind","best"),strict=True):
        assert list(record) == ["root","p","q","gap_low","gap_high"]
        assert record["root"] == name
        p,q,t,v = (int(record[key]) for key in ("p","q","gap_low","gap_high"))
        assert q==10**14
        left,right = Q(p,q),Q(p+1,q)
        assert 0<left<right<1
        if name=="blind":
            assert left**4+left**5<1<right**4+right**5
            assert t==v==0
        else:
            assert left<L<U<right
            def low(x,y):
                return 10**18*6*x**25*(1-y)/(N*sum(y**j for j in range(K))**3)
            assert low(left,right)//1 == t and -((-low(right,left))//1) == v
            assert t < lower*10**18 < upper*10**18 < v
    close = finite_check()
    if details:
        print("Optimum bracket", P, P+1, "in units of 2^-64")
        print("Normalized gap", float(lower), float(upper))
        print("Pairs surviving bin test", sorted(close))
    print("137  Verified 60 coefficient terms, two root brackets and all 10,966 inputs")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    verify("--details" in sys.argv)
