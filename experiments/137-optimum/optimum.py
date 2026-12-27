"""Two limiting comparisons and a permanent cubic tie. Run python run.py 137."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
source = HERE/"margins.py"
if not source.is_file():
    source = HERE.parent/"135-margins"/"margins.py"
study = runpy.run_path(str(source))
A = (4334097,4333841)
B = (2244897,2245129)
N,K = 27,18
DEN = 10**14


def marks(x):
    return [j for j in range(N) if x>>j&1]


def ordered_terms(x):
    out = Counter()
    for i,j,k in permutations(marks(x),3):
        gaps = ((j-i)%N,(k-j)%N,(i-k)%N)
        if sum(gaps)==N:
            out[gaps] += 1
    return out


def coefficients():
    x,y = B
    assert marks(x)==[0,5,8,14,17,21] and marks(y)==[0,3,9,14,17,21]
    def lags(v):
        return Counter((i-j)%N for i,j in permutations(marks(v),2))
    assert lags(x)==lags(y)
    data = ordered_terms(x)
    data.subtract(ordered_terms(y))
    data = {u:v for u,v in data.items() if v}
    # Build the product (xyz)^3 times one pair of factors per cyclic shift.
    poly = {(3,3,3):1}
    for i in range(3):
        for factor in (((1,0,1),(0,1,-1)),((5,0,1),(1,4,-1),(0,5,-1))):
            result = Counter()
            for powers,c in poly.items():
                for u,v,s in factor:
                    key = list(powers)
                    key[i] += u
                    key[(i+1)%3] += v
                    result[tuple(key)] += c*s
            poly = {key:d for key,d in result.items() if d}
    assert data==poly and len(data)==60
    return [(*key,c) for key,c in sorted(data.items())]


def raw(x,t):
    # Evaluate at 2^13. Every coefficient is nonnegative and bounded
    # by the sum of all coefficients, at most 27*6^3 < 2^13.
    packed = 0
    for i in range(N):
        w = sum(1<<(13*j) for j in range(t) if x>>((i-j)%N)&1)
        packed += w**3
    return [packed>>(13*j)&8191 for j in range(3*t-2)]


def polynomial(pair,t):
    x,y = pair
    d = [a-b for a,b in zip(raw(x,t),raw(y,t),strict=True)]
    while d and not d[-1]:
        d.pop()
    return d


def quotient(poly,divisor):
    tail = poly[:]
    out = [0]*(len(poly)+1-len(divisor))
    for j in reversed(range(len(out))):
        c,r = divmod(tail[j+len(divisor)-1],divisor[-1])
        assert r==0
        out[j] = c
        for i,d in enumerate(divisor):
            tail[j+i] -= c*d
    assert not any(tail)
    return out


def W(x,t):
    return sum(x**j for j in range(t))


def G(x,y):
    # At x=y this is the separation on A. Using opposite endpoints
    # bounds it on the interval between them.
    return 6*x**25*(1-y)/(N*W(y,K)**3)


def crossing(x):
    return (x**4+x**5-1)*W(x,18)**3-x**10*W(x,13)**3


def envelope():
    assert A==study["LONG"]
    assert all(not polynomial(A,t) for t in range(1,18))
    assert polynomial(A,18)==[0]*25+[6,-6]
    assert all(not polynomial(B,t) for t in range(1,13))
    divisor = polynomial(B,13)
    assert divisor==[0]*15+[6,-6,0,0,-6,0,6]
    a,b = Q(88,100),Q(90,100)
    assert a**4+a**5>1
    assert -3/a-1/(1-b)+(4*a**3+5*a**4)/(b**4+b**5-1)>0
    for t in range(14,K+1):
        ratio = quotient(polynomial(B,t),divisor)
        for j in range(352,360):
            l,h = Q(j,400),Q(j+1,400)
            low = high = 0
            for c in reversed(ratio):
                low,high = c+min(l*low,h*low),c+max(l*high,h*high)
            assert max(abs(low),abs(high))*W(h,13)**3<W(l,t)**3
    # Check that the single peak of G is before the proposed crossing.
    f = lambda x:25-29*x+29*x**18-25*x**19
    c = Q(892,1000)
    assert f(a)>0>f(c) and crossing(c)<0<crossing(b)
    assert G(a,a)<G(b,b)


def isolate(func,start,end):
    a,b = int(DEN*start),int(DEN*end)
    assert func(Q(a,DEN))<0<func(Q(b,DEN))
    while b-a>1:
        m = (a+b)//2
        if func(Q(m,DEN))<0:
            a = m
        else:
            b = m
    assert func(Q(a,DEN))<0<func(Q(b,DEN))
    return a


def competitors(p,upper):
    masks = sorted(study["rings"]())
    assert len(masks)==len(set(masks))==10966
    low,dlo = study["table"](masks,p,DEN)
    high,dhi = study["table"](masks,p+1,DEN)
    # H lies between low/dhi and high/dlo. All comparisons use integers.
    bounds = [(d,e,int(upper*d*e)) for d,e in zip(dlo,dhi,strict=True)]
    remaining = set()
    for x,y in study["groups"](low,high,bounds):
        if not any(d*low[x][i]-e*high[y][i]>threshold or
                   d*low[y][i]-e*high[x][i]>threshold
                   for i,(d,e,threshold) in enumerate(bounds)):
            remaining.add((x,y))
    assert remaining=={tuple(sorted(A)),B},remaining


def intervals():
    blind = isolate(lambda x:x**4+x**5-1,0,1)
    p = isolate(crossing,Q(892,1000),Q(9,10))
    l,h = Q(p,DEN),Q(p+1,DEN)
    lower,upper = G(l,h),G(h,l)
    assert 0<G(Q(9,10),Q(9,10))<lower<upper
    competitors(p,upper)
    return [("blind",blind,DEN,0,0),
            ("best",p,DEN,lower*10**18//1,-((-upper*10**18)//1))]


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    terms = coefficients()
    envelope()
    rows = intervals()
    # The shared CSV writer resolves its output directory in its own module.
    # Keep both outputs in this study, even for a direct local invocation.
    import csv
    for name,header,data in (("terms","u v s delta",terms),
                             ("intervals","root p q gap_low gap_high",rows)):
        with (HERE/(name+".csv")).open("w",newline="") as stream:
            out = csv.writer(stream,lineterminator="\n")
            out.writerow(header.split())
            out.writerows(data)
    print("137  Both roots isolated, factor and closest pairs verified.")
