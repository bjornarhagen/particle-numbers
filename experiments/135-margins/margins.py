"""Worst pair separation for normalized cubic readings. Run python run.py 135."""
import csv
from fractions import Fraction
from itertools import combinations
from pathlib import Path


HERE = Path(__file__).resolve().parent
N,K = 27,18
CASES = ("case p q classes pairs gap_num gap_den closest_pairs X Y "
         "last_num last_den decimal_safe decimal_grid binary_safe binary_grid bracket")
WITNESSES = "case role X Y tick signed_num signed_den"


def minimum(marks):
    x = sum(1<<i for i in marks)
    # A least nonzero rotation must have its low bit set.
    z = x+(x<<N)
    return min((z>>i)%(1<<N) for i in marks)


LONG = minimum((0,4,8,13,18,22)),minimum((0,4,8,13,17,22))
SEVEN = minimum((0,1,6,10,12,19)),minimum((0,6,7,12,16,25))


def rings():
    for rest in combinations(range(1,N),5):
        first = (0,)+rest
        x = sum(1<<i for i in first)
        if x==minimum(first):
            yield x


def bracket():
    q = 2**64
    def sign(p):
        return (25*q-29*p)*q**18+(29*q-25*p)*p**18
    lo,hi = 0,q
    while hi-lo>1:
        mid = (lo+hi)//2
        if sign(mid)>0:
            lo = mid
        else:
            hi = mid
    assert lo==16440139708703643547 and sign(lo)>0>sign(hi)
    return lo,q


def table(masks,p,q):
    powers = [p**w for w in range(K)]
    weight = 0
    den = []
    for a in powers:
        weight = q*weight+a
        den.append(N*weight**3)
    values = {}
    for x in masks:
        bits = [x>>i&1 for i in range(N)]
        state = [0]*N
        seq = []
        for w,a in enumerate(powers):
            total = 0
            for i,u in enumerate(state):
                v = q*u+a*bits[i-w]
                state[i] = v
                total += v*v*v
            seq.append(total)
        values[x] = seq
    return values,den


def groups(low,high,bounds):
    # Each bound (a,b,c) enforces a*low[y]-b*high[x] <= c for a
    # surviving ordered pair at a tick. Split only across strict gaps.
    rows = [list(low)]
    for i,(a,b,c) in enumerate(bounds):
        keep = []
        for row in rows:
            row.sort(key=lambda x:low[x][i])
            start = 0
            top = high[row[0]][i]
            for j in range(1,len(row)):
                y = row[j]
                if a*low[y][i]-b*top>c:
                    if j-start>1:
                        keep.append(row[start:j])
                    start = j
                    top = high[y][i]
                else:
                    top = max(top,high[y][i])
            if len(row)-start>1:
                keep.append(row[start:])
        rows = keep
    for row in rows:
        yield from combinations(sorted(row),2)


def difference(values,den,x,y):
    for u,v,d in zip(values[x],values[y],den,strict=True):
        yield Fraction(u-v,d)


def nearest(values,den,G):
    bounds = [(1,1,int(G*d)) for d in den]
    best,count,pair = G,0,None
    for x,y in groups(values,values,bounds):
        gap = max(map(abs,difference(values,den,x,y)))
        if gap<best:
            best,count,pair = gap,0,None
        if gap==best:
            count += 1
            if pair is None or (x,y)<pair:
                pair = x,y
    assert count>0
    return best,count,pair


def certify(low,dlo,p,q):
    high,dhi = table(low,p+1,q)
    # G is bounded above by taking r^25 at u and 1-r,W^-3 at ell.
    upper = Fraction(6*(p+1)**25*(q-p)*q**25,dlo[-1])
    lower = Fraction(6*p**25*(q-p-1)*q**25,dhi[-1])
    assert 0<lower<upper
    bounds = [(a,b,int(upper*a*b)) for a,b in zip(dlo,dhi,strict=True)]
    found = False
    for x,y in groups(low,high,bounds):
        if (x,y)==tuple(sorted(LONG)):
            found = True
            continue
        if not any(a*low[x][i]-b*high[y][i]>c or a*low[y][i]-b*high[x][i]>c
                   for i,(a,b,c) in enumerate(bounds)):
            print("135 unresolved bracket competitor",x,y)
            return 0
    assert found
    return 1


def precision(values,den,pair,gap,base):
    if not gap:
        return None,None
    safe = 0
    while base**safe*gap<=1:
        safe += 1
    for digits in range(safe+1):
        scale = base**digits
        def code(x):
            return tuple((scale*u+d//2)//d for u,d in zip(values[x],den,strict=True))
        if code(pair[0])==code(pair[1]):
            continue
        if len({code(x) for x in values})==len(values):
            return safe,digits
    raise AssertionError("Rounding exceeded the error guarantee")


def measure(name,masks,p,q,witnesses):
    values,den = table(masks,p,q)
    G = Fraction(6*p**25*(q-p)*q**25,den[-1])
    assert list(difference(values,den,*LONG))==[0]*(K-1)+[G]
    seven = list(difference(values,den,*SEVEN))
    assert seven[:7]==[0]*6+[Fraction(6*p**8*q**10,den[6])]
    gap,count,pair = nearest(values,den,G)
    final = sorted(v[-1] for v in values.values())
    last = Fraction(min(y-x for x,y in zip(final,final[1:])),den[-1])
    assert last<=gap
    for role,(x,y) in (("closest",pair),("long",LONG),("seven",SEVEN)):
        for t,r in enumerate(difference(values,den,x,y),1):
            witnesses.append((name,role,x,y,t,r.numerator,r.denominator))
    dec = precision(values,den,pair,gap,10)
    binary = precision(values,den,pair,gap,2)
    bracket_pass = certify(values,den,p,q) if name=="near_peak" else None
    m = len(masks)
    return (name,p,q,m,m*(m-1)//2,gap.numerator,gap.denominator,count,*pair,
            last.numerator,last.denominator,*dec,*binary,bracket_pass)


def save(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(header.split())
        for row in rows:
            assert len(row)==len(header.split())
            out.writerow(row)


if __name__=="__main__":
    masks = sorted(rings())
    assert len(masks)==len(set(masks))==10966
    cases = [("seventh",1,7),("third",1,3),("half",1,2),("three_quarters",3,4),
             ("nine_tenths",9,10),("uniform",1,1),("near_peak",*bracket())]
    witnesses = []
    results = [measure(name,masks,p,q,witnesses) for name,p,q in cases]
    save("cases",CASES,results)
    save("witnesses",WITNESSES,witnesses)
    print("135  Recorded seven retentions and three witness histories per retention.")
