"""Cross-check 193 by projecting packed integer correlations."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import csv
import struct
import sys


HERE = Path(__file__).resolve().parent


def check(name,fields,rows):
    with (HERE/(name+".csv")).open() as stream:
        raw = csv.reader(stream)
        assert next(raw)==fields.split()
        for a,b in zip(raw,rows,strict=True):
            assert a==list(map(str,b)),(name,a,b)


def positions(gaps,signs):
    X = set()
    j = 0
    for g,a in zip(gaps,signs,strict=True):
        X.update((j,j+(2 if a=="+" else 4),j+6))
        j += g
    return X


def inputs(n):
    if n==69:
        return tuple(positions([13]+[14]*4,s) for s in ("+++--","--+++"))
    E = n-671
    X = set()
    step = 0
    side = 5 if n==137 else 24
    for i in range(side):
        offsetL = (2 if i==0 else 4)
        offsetR = (4 if i==1 else 2)
        for z in (0,offsetL,6):
            X.add((z-step)%n)
        for z in (0,offsetR,6):
            X.add(z+step+13)
        adjustment = 0 if n==137 else max(0,min(4,E//2-4*(side-2-i)))
        step += 14+adjustment
    Y = {(19-i)%n for i in X}
    assert len(Y)==len(X)==side*6
    return X,Y


def marks(n,X):
    masks = [sum(1<<((i-k)%n) for i in X) for k in range(10)]
    C = [(masks[0]&x).bit_count() for x in masks]
    T = {(d,j):(masks[0]&masks[d]&masks[j]).bit_count()
         for d in range(2,10) for j in range(1,d)}
    assert all(T[d,j]==0 or j in (2,d-2) or (d==9 and j in (4,5)) for d,j in T)
    assert T[9,4]+T[7,2]==C[5]==T[9,5]+T[7,5]
    c = [T[d,2]-T[d,d-2] for d in range(6,10)]
    return C,T,(*c,c[0]+c[2]+c[3])


def raw(n,X,s,t):
    # A single window count for each end point, via a doubled bit list.
    z = sum((1<<j)+(1<<(j+n)) for j in X)
    a,b = (1<<s)-1,(1<<t)-1
    return sum(((z>>i)&a).bit_count()**2*((z>>(i+s-t))&b).bit_count() for i in range(n))


def inversion(n,X,C,T):
    assert raw(n,X,1,1)==C[0]
    valid = 1
    for d in range(5,10):
        s = d+1
        S = sum(w for (h,j),w in T.items() if h==d)
        if d==5:
            assert S==0
        if d==6:
            assert S==C[0]//3
        A = 3*C[d]+2*S
        tests = [(1,A,1)]
        if d>=6:
            tests.append((3,A+2*T[d,d-2],2))
        if d>=7:
            tests.append((d-1,A+2*S,6))
            assert (A+2*S)%6==(A+2*((2*A)%3))%6
        for t,goal,step in tests:
            lower = t*C[0]
            for r in range(1,d):
                u = min(t,s-r)+max(0,t-r)
                lower += 3*u*C[r]
                for j in range(1,r):
                    middle = max(0,min(t-r+j,s-r))
                    lower += 2*(u+middle)*T[r,j]
            assert raw(n,X,s,t)-lower==goal
            for sign in (-1,1):
                obs = Q(goal)+sign*Q(99*s*s*t,30000)
                q = round((obs-goal%step)/step)
                assert q*step+goal%step==goal and 2*s*s*t<=300*step
            valid += 1
    assert valid==13


def cases():
    for k in (1,2):
        for gaps in product(range(11,19),repeat=k):
            for signs in product("+-",repeat=k):
                n = sum(gaps)
                X = positions(gaps,signs)
                C,T,v = marks(n,X)
                assert C[0]==3*k and C[1:6]==[0,k,0,k,gaps.count(11)]
                inversion(n,X,C,T)
                pred = [0]*4
                for i,(g,a) in enumerate(zip(gaps,signs,strict=True)):
                    pred[0] += 1 if a=="+" else -1
                    if g<14 and a==signs[(i+1)%k]:
                        pred[g-10] -= 1 if a=="+" else -1
                assert tuple(pred)==v[:4]
                yield "-".join(map(str,gaps)),"".join(signs),n,*v


def widths(n,X):
    H = [int(j in X) for j in range(n)]
    A = [0]*n
    for s in range(1,2*n//3+1):
        A = [v+H[j+1-s] for j,v in enumerate(A)]
        yield A


def rows(n,X):
    # In base 2^32, cyclic multiplication with the reversed marks
    # gives the windows with the short factor replaced by a single tap.
    r = sum(1<<(32*(-j%n)) for j in X)
    mod = (1<<(32*n))-1
    assert n*len(X)**2<1<<31
    for s,H in enumerate(widths(n,X),1):
        z = int.from_bytes(struct.pack("<"+"I"*n,*(a*a for a in H)),"little")
        coeff = (z*r)%mod
        yield struct.unpack("<"+"I"*s,coeff.to_bytes(4*n,"little")[:4*s])


def W(n,X):
    return marks(n,X)[2][-1]


def summary(n,X,Y):
    peaks = [(Q(0),0,0)]*3
    for s,(A,B) in enumerate(zip(rows(n,X),rows(n,Y),strict=True),1):
        d = 0
        for t,(a,b) in enumerate(zip(A,B,strict=True),1):
            d += a-b
            if s<=9 and d:
                return None
            for k in (1,0 if s<=10 else 2):
                if peaks[k][0]*(s*s*t)<abs(d):
                    peaks[k] = Q(abs(d),s*s*t),s,t
    return tuple(i for part in peaks for i in part)


def bounds():
    for n in (69,137,671,672,698):
        X,Y = inputs(n)
        data = summary(n,X,Y)
        assert data[:3]==(Q(1,150),10,3)
        assert abs(W(n,X)-W(n,Y))==2
        yield n,"primary",W(n,X),W(n,Y),*data
        if n==69 and data[3]>Q(1,150):
            other = [positions([13,14,14,14,14],
                               ["-" if j>>i&1 else "+" for i in range(4,-1,-1)])
                     for j in range(32)]
            usable = []
            for a,b in combinations(range(32),2):
                p,q = other[a],other[b]
                if W(n,p)!=W(n,q):
                    d = summary(n,p,q)
                    if d:
                        usable.append((d[3],a,b,d))
            _,a,b,d = min(usable)
            yield n,f"best-{a}-{b}-of-{len(usable)}",W(n,other[a]),W(n,other[b]),*d


def controls():
    assert 972*150<221**2*3
    common = None
    for n in range(671,699):
        X,Y = inputs(n)
        assert X^Y=={j%n for j in (-12,-10,2,4,15,17,29,31)}
        local = [{j for j in range(-231,251) if j%n in z} for z in (X,Y)]
        if common is None:
            common = local
        assert local==common
        maxdiff,peak = 0,0
        # Obtain Y's window counts by reflecting the endpoint of X.
        for s,U in enumerate(widths(n,X),1):
            v = sum(abs(u-U[(18+s-j)%n]) for j,u in enumerate(U))
            maxdiff = max(v,maxdiff)
            center = Q(3) if s<=18 else Q(3*s,14)+Q(3*(672-n),28)
            peak = max(peak,abs(max(U)-center),abs(min(U)-center))
        assert peak<=Q(9,2) and maxdiff<=16
        yield "windows",n,maxdiff,int(28*peak)
    for n in (69,137,671,672,698):
        X,Y = inputs(n)
        for a,b in ((X,Y),(Y,X)):
            A,B = raw(n,a,10,3),raw(n,b,10,3)
            assert abs(A-B)==2 and abs(W(n,a)-W(n,b))==2
            assert abs((A+B)//2-A)==1
            for z in (99,101):
                y = A+Q(z,200)*(B-A)
                assert round((y-A)/2)*2+A==(A if z==99 else B)
            yield "swap",n,W(n,a),W(n,b)
    for n in (69,137,1000003):
        yield "precision",n,n*(n//3)*(n-(n+2)//3)**2,300*n


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    check("cases","gaps signs n c6 c7 c8 c9 winding",cases())
    check("bounds","n sample X Y ten s10 t10 full s t extra s_extra t_extra",bounds())
    check("controls","test n a b",controls())
    if "--details" in sys.argv:
        print("193 checked 272 local cases and 28 mirror controls")
    print("193 verified")
