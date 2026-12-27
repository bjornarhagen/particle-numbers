"""Independent replay of the seven incoming-ray integrals and threshold shifts."""
import argparse
import csv
from fractions import Fraction as Q
from math import ceil, floor, isqrt
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
LIB = HERE/"check199.py"
CHECK = runpy.run_path(str(LIB if LIB.exists() else HERE.parent/"199-imaginary"/"check.py"))
END,EXTRA = Q(48707084490,10**10),Q(2,10**10)
D = 2**72
NAMES = ("P","I","M","X","Z","L","R")


def rows(name,source=None):
    csv.field_size_limit(1<<20)
    f = HERE/(name+".csv")
    if not f.exists() and source:
        f = HERE.parent/source/f.name
    with f.open(newline="") as stream:
        return list(csv.DictReader(stream))


def span(a,b):
    assert a<=b
    return floor(a*D),ceil(b*D)


def add(*args):
    return sum(a for a,b in args),sum(b for a,b in args)


def scale(n,pair):
    a,b = pair
    return (n*a,n*b) if n>=0 else (n*b,n*a)


def times(p,q):
    vals = [x*y for x in p for y in q]
    return min(vals)//D,-((-max(vals))//D)


def frac(p,q):
    assert q[0]*q[1]>0
    return times(p,span(Q(D,q[1]),Q(D,q[0])))


def square(u):
    lo,hi = times(u,u)
    return max(lo,0),hi


def angle_loss(x):
    assert 0<=x<5
    s = term = Q(1)
    for n in range(1,21):
        term *= -x/(4*n)
        s += term
    return s-term*x/84,s


def sample(data,left,r):
    nums = CHECK["reduce_time"](data,16*(r-left))
    a,b,c,e,u = CHECK["sample"](nums,CHECK["powers"]((END-r)/4))
    return a//u,b//u,c//(4*u),e//(4*u)


def verify_steps(groups,m,records):
    acc = [(0,0)]*7
    for j,data in enumerate(groups):
        left = Q(j,16)
        length = min(Q(1,16),END-left)
        h = length/m
        def radius(dx):
            total,t,x,_ = CHECK["size"](data,dx)
            base = Q(1,10**10) if dx else Q(13,10**14)
            return base+total/2**42+Q(1,2**47)+(t+x)*(h/2+EXTRA)+EXTRA*x
        errors = [radius(0)]*2+[radius(1)]*2
        for k in range(m):
            t = left+k*h
            t1 = t+h
            high = t1+(EXTRA if t1==END else 0)
            assert left<=t<t1<=high<=left+Q(1,16)
            coords = sample(data,left,(t+t1)/2)
            vals = []
            for n,e in zip(coords,errors,strict=True):
                y = Q(n,2**48)
                vals.append(span(y-e,y+e))
            a,b,c,d = vals
            drop = span(angle_loss(high)[0],angle_loss(t)[1])
            gap = span(h,high-t)
            start = (0,gap[1])
            j0 = times(scale(-2,a),b)
            first = scale(-2,add(times(d,a),times(c,b)))
            base = (17*D//16,)*2
            r0 = add(base,scale(-3,square(a)),scale(-1,square(b)))
            q0 = add(base,scale(-1,square(a)),scale(-3,square(b)))
            p = add(acc[0],times(j0,start))
            i = add(acc[1],times(q0,start))
            z = times(p,add(square(b),scale(-1,square(a))))
            l = add(times(j0,i),times(r0,p))
            pieces = j0,q0,times(a,drop),first,z,l,r0
            acc = [add(v,times(gap,w)) for v,w in zip(acc,pieces,strict=True)]
        row = records.pop((m,j+1))
        for key,value in zip(NAMES,acc,strict=True):
            assert value==(int(row[key+"lo"]),int(row[key+"hi"])),(m,j+1,key)
    return dict(zip(NAMES,acc,strict=True))


def load_values():
    nodes = rows("nodes","183-slips")
    assert all(int(r["passed"]) for r in nodes)
    values = {r["test"]:span(Q(r["lower"]),Q(r["upper"])) for r in nodes}
    slope,k = values["slope"],values["curvature"]
    assert values["velocity"][1]<0 and slope[0]>0>k[1]
    d, = [span(Q(r["lower"]),Q(r["upper"])) for r in rows("constants","196-cap") if r["item"]=="d"]
    assert d[0]>0
    return slope,k,d


def expand(final,s,k,d):
    p,i,M,X,Z,L,r = [final[key] for key in NAMES]
    one,two = (D,D),(2*D,2*D)
    checks = {}
    checks["L_minus_PI_2Z"] = add(L,scale(-1,times(p,i)),scale(-2,Z))
    assert checks["L_minus_PI_2Z"][0]<=0<=checks["L_minus_PI_2Z"][1]
    if max(p[1],i[1])>=0:
        return checks
    r0 = add(frac(scale(2,k),p),scale(-1,s))
    final["r0"] = r0
    if r0[0]<=0:
        return checks
    a,b = add(square(s),square(r0))
    y = add(r0,(isqrt(a*D),isqrt(b*D-1)+1))
    ds = frac(scale(-1,times(d,i)),two)
    dk = scale(-1,times(d,add(frac(L,(4*D,4*D)),frac(X,two))))
    final.update(y=y,critical=frac(y,d),ds=ds,dk=dk,dP=M)
    u = times(ds,add(one,scale(-1,frac(s,y))))
    v = frac(scale(-2,dk),p)
    w = frac(times(scale(2,k),M),square(p))
    direct = add(u,v,w)
    reduced = add(frac(times(times(d,s),i),scale(2,y)),frac(times(d,add(Z,X)),p),w)
    both = max(direct[0],reduced[0]),min(direct[1],reduced[1])
    assert both[0]<=both[1]
    final.update(direct=direct,reduced=reduced,intersection=both)
    checks.update(plus=both,minus=scale(-1,both),
                  margin=add(square(both),span(Q(-1,10000),Q(-1,10000))),
                  no_k=add(u,w),no_P=add(u,v),no_Jx=add(u,w,frac(times(d,L),scale(2,p))))
    for tag,n in [("below",-1),("at",0),("above",1)]:
        z = add(y,times(d,span(Q(n,100),Q(n,100))))
        checks[tag] = add(frac(add(square(z),scale(-1,square(s))),scale(2,z)),scale(-1,r0))
    assert checks["at"][0]<=0<=checks["at"][1]
    return checks


def table(name,key):
    records = rows(name)
    vals = {(int(r["slabs"]),int(r[key]) if key=="step" else r[key]):r for r in records}
    assert len(records)==len(vals)
    return vals


def verify(details):
    prec = load_values()
    groups = []
    steps = [r for r in rows("steps","156-persist") if int(r["id"])==2]
    assert len(steps)==208
    for n,row in enumerate(steps[:78],1):
        assert n==int(row["step"])
        a = list(map(int,row["coefficients"].split()))
        assert len(a)==17*257
        groups.append([a[j*257:(j+1)*257] for j in range(17)])
    rays,limits,tests = table("rays","step"),table("limits","item"),table("controls","test")
    for m in (1,16,128):
        result = verify_steps(groups,m,rays)
        comparisons = expand(result,*prec)
        for src,records in [(result,limits),(comparisons,tests)]:
            for key,(a,b) in src.items():
                row = records.pop((m,key))
                assert a==int(row["lower"])<=int(row["upper"])==b,(m,key)
                if records is tests:
                    assert int(row["sign"])==int(a>0)-int(b<0)
                if details:
                    print(m,key,a/D,b/D)
    assert not (rays or limits or tests)
    a,b = result.get("intersection",(0,0))
    print("212 replayed. Finest strict sign",int(a>0)-int(b<0),
          "margin",comparisons.get("margin",(0,0))[0]>0)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    verify(parser.parse_args().details)
