"""Independent weighted counts, mark comparisons and register histories."""
from collections import Counter
import csv
from fractions import Fraction
from itertools import accumulate, combinations
from math import comb, gcd
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def read(name,columns):
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==columns.split()
        yield from data


def check(data,*values):
    actual = next(data)
    assert actual==list(map(str,values)),(actual,values)


def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0


def types(n):
    for u in range(n//3+1):
        if (n-3*u)%2==0:
            yield u,(n-3*u)//2


def binary(u,v):
    # Burnside by explicit permutation cycle lengths. Average
    # reflections separately over their zero-, one- and two-fix types.
    k = u+v
    rotations = mirrors = 0
    for j in range(k):
        cycles = gcd(j,k)
        block = k//cycles
        if u%block==0:
            rotations += comb(cycles,u//block)
        fixed = 1 if k%2 else (2 if j%2==0 else 0)
        for z in range(fixed+1):
            if (u-z)%2==0:
                mirrors += comb(fixed,z)*choose((k-fixed)//2,(u-z)//2)
    assert rotations%k==mirrors%k==0
    return rotations//k,mirrors//k


def crossing(f):
    lo,hi = 0,10**14
    while lo+1<hi:
        mid = (lo+hi)//2
        if f(Fraction(mid,10**14))<0:
            lo = mid
        else:
            hi = mid
    return lo,hi


def roots():
    for a,b,c,sign in ((1,2,3,0),(3,4,5,0),(1,3,4,-1),(2,3,5,1)):
        lo,hi = crossing(lambda r:r**b+r**c-1)
        left,right = crossing(lambda r:r**(b-a)+r**b-1-r**(b-a+c))
        assert int(lo>right)-int(hi<left)==sign
        if not sign:
            assert (lo,hi)==(left,right)
            # Divide the blind polynomial by x^c+x^b-1.
            p = [0]*(b-a+c+1)
            p[0],p[b-a],p[b],p[-1] = 1,-1,-1,1
            while len(p)>c:
                offset = len(p)-1-c
                v = p.pop()
                p[offset+b] -= v
                p[offset] += v
            assert not any(p)


def counts(details):
    data = read("counts","n perrin necklaces symmetric pairs")
    lower,upper = crossing(lambda r:r*r*(1+r)-1)
    total = 0
    for n in range(1,201):
        P = N = R = 0
        for u,v in types(n):
            P += Fraction(n*comb(u+v,u),u+v)
            all_words,symmetric = binary(u,v)
            N += all_words
            R += symmetric
        A = (N-R)//2
        assert N==2*A+R and (A>0)==(n==15 or n>=17)
        check(data,n,P,N,R,A)
        if n>3 and all(n%j for j in range(2,n)):
            assert P==n*N
        if n>=100:
            denominator = 10**(14*n)
            assert 999*denominator<2000*n*A*lower**n
            assert 2000*n*A*upper**n<1001*denominator
        if n<=30:
            total += enumerate_pairs(n,N,R)
        if details and n in (15,17,19,137,200):
            print("157",n,"pairs",A)
    assert not list(data)
    return total


def rotate(w):
    return min(w[-j:]+w[:-j] for j in range(len(w)))


def placements(labels,n):
    # Code starting label of each gap from its two endpoints.
    gaps = [((3,1),(4,2))[u][v] for u,v in zip(labels,labels[1:]+labels[:1])]
    assert sum(gaps)==n
    return dict(zip(accumulate(gaps[:-1],initial=0),labels,strict=True))


def histories(bits):
    # One step in the basis 1,beta,beta^2, without packing.
    n = len(bits)
    row = [(0,0,0)]*n
    for _ in range(2*n):
        row = [(bit+c,a,b-c) for bit,(a,b,c) in zip(bits,row[-1:]+row[:-1],strict=True)]
        yield row


def compare(labels,n):
    X,Y = (placements(w,n) for w in (labels,labels[::-1]))
    for dx,dy in ((0,0),(1,1),(0,1),(1,0)):
        def profile(r):
            return [sum(r.get((i+t)%n)==dy for i in r if r[i]==dx) for t in range(n)]
        assert profile(X)==profile(Y)
    u,v = [tuple(int(i in r) for i in range(n)) for r in (X,Y)]
    assert rotate(v) not in (rotate(u),rotate(u[::-1]))
    for p,q in zip(histories(u),histories(v),strict=True):
        assert Counter(p)==Counter(q)
    return u,v


def enumerate_pairs(n,N,R):
    representatives = set()
    for u,v in types(n):
        for ones in combinations(range(u+v),v):
            representatives.add(rotate(tuple(int(i in ones) for i in range(u+v))))
    symmetric = 0
    for x in representatives:
        y = rotate(x[::-1])
        if x==y:
            symmetric += 1
        elif x<y:
            compare(x,n)
    assert N==len(representatives) and R==symmetric
    return (N-R)//2


def multiply(u,v):
    p = [0]*5
    for j,a in enumerate(u):
        for k,b in enumerate(v):
            p[j+k] += a*b
    for j in (4,3):
        p[j-3] += p[j]
        p[j-1] -= p[j]
    return tuple(p[:3])


def mixed(z):
    it = histories(z)
    next(it)
    early = next(it)
    for _ in range(5):
        late = next(it)
    return tuple(map(sum,zip(*(multiply(multiply(a,a),b)
                               for a,b in zip(late,early,strict=True)))))


def probe(data,n,u,v,spread=False):
    if spread:
        labels = tuple(i for k in (9,10,11,13) for i in [*[0]*k,1])
    else:
        labels = (0,)*(u-1)+(1,)*(v-1)+(0,1)
    assert labels.count(0)==u and labels.count(1)==v
    x,y = compare(labels,n)
    def first(a,b):
        for j,(p,q) in enumerate(zip(a,b),1):
            if Counter(p)!=Counter(q):
                return j
        return 0
    def words(z):
        return [[(z+z)[j:j+t] for j in range(n)] for t in range(1,8)]
    def half(z):
        return [[int("".join(map(str,w[::-1])),2) for w in row] for row in words(z)]
    def reverse(z):
        it = histories(z[::-1])
        return [next(it) for _ in range(7)]
    widths = [first(f(x),f(y)) for f in (words,half,reverse)]
    assert widths==[0 if spread else 7]*3
    if spread:
        for t in (8,9):
            def deck(z):
                return Counter((z+z)[j:j+t] for j in range(n))
            assert deck(x)==deck(y)
    delta = tuple(a-b for a,b in zip(mixed(x),mixed(y)))
    beta7 = (1,0,0)
    for _ in range(7):
        beta7 = multiply(beta7,(0,1,0))
    multiple = 0 if spread else -2
    assert delta==tuple(multiple*a for a in beta7)
    check(data,n,u,v,"spread" if spread else "run",*widths,multiple)


def verify(details):
    roots()
    total = counts(details)
    probes = read("probes","n u v layout binary half reverse mixed")
    for n in range(15,65):
        if n!=16:
            u = 4-n%2
            probe(probes,n,u,(n-3*u)//2)
    probe(probes,137,43,4)
    probe(probes,137,43,4,True)
    assert next(probes,None) is None
    print("157 verified 200 sizes,",total,"enumerated pairs, 51 probes and four root tests")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    verify("--details" in sys.argv)
