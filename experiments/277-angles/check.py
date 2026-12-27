"""277. Exterior rotation recurrence and homogeneous sine coordinates."""
import argparse
import csv
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, isqrt, prod
from pathlib import Path


# y=sin²(theta/2)=(a+b sqrt(d))/q
VALUES = {
    "eighth":(2,-1,2,4), "central":(3,-1,3,6),
    "right":(1,0,0,2), "near":(8,0,0,13), "half":(1,0,0,5),
    "gold":(-1,1,5,2), "silver":(0,1,2,2), "root":(-1,1,2,1)
}
CERT = {"gold":1, "silver":1, "root":2}


def records(filename,names):
    with (Path(__file__).resolve().parent/(filename+".csv")).open(newline="") as file:
        reader = csv.reader(file)
        assert next(reader)==names.split()
        return list(reader)


def orthogonal_minors(m,k):
    K = k*(m+1-k)
    sets = list(combinations(range(m+1),k))
    indices = {I:idx for idx,I in enumerate(sets)}
    masks = [sum(2**j for j in J) for J in sets]
    connections = []
    for J in sets:
        edges = []
        for l,j in enumerate(J):
            for r,weight in ((j+1,m-j),(j-1,-j)):
                if weight and r not in J:
                    target = J[:l]+(r,)+J[l+1:]
                    edges.append((indices[target],weight))
        connections.append(edges)

    polys = {}
    for source,J in enumerate(sets):
        last = [0]*len(sets)
        row = [int(v==source) for v in range(len(sets))]
        seq = [row]
        for r in range(K+1):
            acc = [(K-r+1)*v for v in last]
            for v,edges in zip(row,connections):
                for i,w in edges:
                    acc[i] += w*v
            assert all(x%(r+1)==0 for x in acc)
            last,row = row,[x//(r+1) for x in acc]
            seq.append(row)
        assert not any(row)
        for i,v in enumerate(zip(*seq[:-1])):
            assert next(j for j,a in enumerate(v) if a)==sum(abs(a-b) for a,b in zip(sets[i],J))
            polys[i,source] = tuple((j,a) for j,a in enumerate(v) if a)

    for (i,j),P in polys.items():
        Q = [0]*(K+1)
        for r,a in P:
            for s,b in polys[j,i]:
                assert (r+s)%2==0
                Q[(r+s)//2] += a*b*(-1)**s
        if i==0:
            L = sum(sets[j])-sum(sets[0])
            assert Q[L]>0 and sum(x!=0 for x in Q)==1
            if L in (0,K):
                assert Q[L]==1
        yield masks[i],masks[j],Q


def weights(name,K):
    a,b,d,q = VALUES[name]
    xs,ys = [],[]
    for j in range(K+1):
        r,t = 1,0
        for i in range(K):
            u,v = (a,b) if i<j else (q-a,-b)
            r,t = r*u+d*t*v,r*v+t*u
        xs.append(r)
        ys.append(t)
    return xs,ys,d,q**K


def signed(a,b,d):
    if not b:
        return (a>0)-(a<0)
    # sqrt(d) irrational
    return 1 if a+isqrt(d*b*b)>=0 and b>0 or b<0 and a>isqrt(d*b*b) else -1


def bounds(value,bits):
    a,b,d,q = value
    f = 1<<bits
    lo = isqrt(d*f*f)
    hi = lo+(lo*lo<d*f*f)
    ends = [F(a*f+b*t,q*f) for t in (lo,hi)]
    return min(ends),max(ends)


def cmp(v,w):
    if v[2]==w[2]:
        return signed(v[0]*w[3]-w[0]*v[3],v[1]*w[3]-w[1]*v[3],w[2])
    if not v[1] and not w[1]:
        return signed(v[0]*w[3]-w[0]*v[3],0,0)
    for bits in (64,128,256,512,1024):
        lo,hi = bounds(v,bits)
        r,s = bounds(w,bits)
        if hi<r:
            return -1
        if s<lo:
            return 1
    raise AssertionError("unresolved comparison")


def conjugate(name,K,minimum):
    a,b,d,q = VALUES[name]
    p,r,field,den = minimum
    assert field==d
    norm = F(p*p-r*r*d,den*den)
    factor = F((q-a)**2-b*b*d,q*q)
    integer = norm*(CERT[name]/factor)**K
    assert integer.denominator==1 and integer
    # x' = y'/(1-y'), exp(2b)=(1+u)/(1-u).
    _,top = bounds((a,-b,d,q),104)
    assert top<0
    u = F(isqrt((-top/(1-top))*(1<<208)//1),1<<104)
    assert 0<u<1
    low,high = bounds((p,-r,d,den),104)
    assert max(abs(low),abs(high))<=((1+u)/(1-u))**K


def singular(m,p,q):
    k = p+q
    rows = list(range(q))+list(range(m-p+1,m+1))
    cols = [j for j in range(k+1) if j!=k-1]
    # B(-t) on interchanged masks, clearing individual scales.
    def cell(i,j):
        return sum((-p)**a*q**(i-a)*comb(m-j,a)*comb(j,i-a) for a in range(i+1))
    if m==k:
        assert cell(p,1)==0
    matrix = [[cell(i,j) for j in cols] for i in rows]
    previous = 1
    for r in range(k-1):
        keep = next((i for i in range(r,k) if matrix[i][r]),None)
        if keep is None:
            return True
        matrix[keep],matrix[r] = matrix[r],matrix[keep]
        for i in range(r+1,k):
            for j in range(r+1,k):
                det = matrix[r][r]*matrix[i][j]-matrix[i][r]*matrix[r][j]
                assert det%previous==0
                matrix[i][j] = det//previous
        previous = matrix[r][r]
    return matrix[-1][-1]==0


def distance(name,m):
    xs,ys,d,w = weights(name,m)
    p,q = 0,0
    i = 0 if signed(xs[-1]-xs[0],ys[-1]-ys[0],d)>0 else m
    for j in range(m+1):
        a,b = xs[j]*comb(m,j),ys[j]*comb(m,j)
        assert signed(a,b,d)>0
        # (1-a²) times w by summing the absolute scaled differences.
        if j!=i:
            p += a
            q += b
    assert p+xs[i]==w and q+ys[i]==0
    num = 4*(p*xs[i]+d*q*ys[i])
    rad = 4*(q*xs[i]+p*ys[i])
    h = gcd(num,rad,w*w)
    assert signed((w*w)*4-(1<<m)*num,-(1<<m)*rad,d)>=0
    return f"{num//h} {rad//h} {d} {w*w//h}"


def projection(m):
    def integral(p):
        return sum(F(v*comb(m,i),2**m*(j+i+1))
                   for j,v in enumerate(p) for i in range(m+1) if (j+i)%2==0)
    old,poly = [0],[1]
    trace = 0
    result = F(1,m+1)
    for j in range(m+1):
        assert integral(poly)==result
        trace += (2*j+1)*result
        if j==m:
            break
        coeff = [F((2*j+1)*t-j*u,j+1) for t,u in zip([0]+poly,old+[0,0])]
        old,poly = poly,coeff
        result *= F(m-j,m+j+2)
    assert trace==1 and result==F(1,(2*m+1)*comb(2*m,m))
    return result


def scan(m,k,data):
    K = k*(m+1-k)
    transforms = {key:weights(key,K) for key in VALUES}
    best = {}
    zeros = dict.fromkeys(VALUES,0)
    count = 0
    for mask,cols,poly in orthogonal_minors(m,k):
        count += 1
        for key,(xs,ys,d,q) in transforms.items():
            a = sum(x*y for x,y in zip(xs,poly))
            b = sum(x*y for x,y in zip(ys,poly))
            assert signed(a,b,d)>=0
            zeros[key] += int(a==0 and b==0)
            if key in best:
                p,r,I,J = best[key]
                ordering = signed(a-p,b-r,d)
                if ordering>0 or ordering==0 and (mask,cols)>(I,J):
                    continue
            best[key] = a,b,mask,cols
    assert count==comb(m+1,k)**2
    minima = {}
    for key,(a,b,mask,cols) in best.items():
        _,_,d,q = transforms[key]
        h = gcd(a,b,q)
        minima[key] = a//h,b//h,d,q//h
        values = zeros[key],mask,cols,*minima[key]
        assert data.pop((m,k,key))==values,(m,k,key,values)
        if key in CERT:
            assert not zeros[key]
            conjugate(key,K,minima[key])
        assert cmp(minima[key],(1,0,0,1<<K))<=0
    return minima


def run(details):
    entries = records("minors","m k tilt zeros rows columns a b d q")
    data = {(int(m),int(k),tag):tuple(map(int,v)) for m,k,tag,*v in entries}
    tests = records("controls","test value passed")
    scores = {name:(v,int(passed)) for name,v,passed in tests}
    assert len(data)==len(entries) and len(scores)==len(tests)
    misses = []
    def test(name,value,ok=True):
        assert scores.pop(name)==(str(value),int(ok)),name
        if not ok:
            misses.append(name)

    for p in range(1,13):
        for q in range(1,14-p):
            if gcd(p,q)==1:
                for m in range(p+q,p+q+4):
                    assert singular(m,p,q)
                    test(f"zero_{p}_{q}_{m}",0)
    for m in range(1,17):
        test(f"lambda_{m}",projection(m))
    wins = 0
    for m in range(1,9):
        best = {}
        for k in range(1,(m+1)//2+1):
            current = scan(m,k,data)
            for label,value in current.items():
                if label not in best or cmp(value,best[label])<0:
                    best[label] = value
        def fails(label):
            return best[label][:2]==(0,0)
        assert fails("half")== (m>=5)
        assert fails("right")== (m>=2)
        if m==4:
            assert fails("central")
        test(f"near_{m}",int(fails("near")),not fails("near"))
        result = min(cmp(best["gold"],best[k]) for k in ("root","silver"))
        test(f"gold_{m}",result,result>=0)
        wins += int(m>1 and cmp(best["near"],best["gold"])>0)
        even = sum(comb(m,j) for j in range(0,m+1,2))
        odd = sum(comb(m,j) for j in range(1,m+1,2))
        assert even==odd==2**(m-1)
        test(f"gap_{m}",F(1,even))
        for name in CERT:
            test(f"tv2_{name}_{m}",distance(name,m))
        if details:
            print("277 m",m,"gold result",result,"cumulative rational wins",wins)
    test("rational_wins",wins,wins>0)
    assert not data and not scores
    print("277 verified",len(entries),"minima and",len(tests),"controls, misses",misses)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details",action="store_true")
    run(cli.parse_args().details)
