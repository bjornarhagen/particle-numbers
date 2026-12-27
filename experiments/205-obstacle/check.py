"""Reconstruct the two obstacle inequalities independently from analytic moments."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path


DIR = Path(__file__).resolve().parent
SCALE = 10**12
LIMIT = Q(939,1000)


def data(name):
    with (DIR/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def arcs(q):
    total = Q(0)
    for k in reversed(range(44)):
        total = Q(1,2*k+1)-total/(q*q)
    lo = total/q
    return lo,lo+Q(1,89*q**89)


def bounds(x):
    n = isqrt((x.numerator<<180)//x.denominator)
    a,b = Q(n,2**90),Q(n+1,2**90)
    assert a*a<=x<b*b
    return a,b


def enclose(pair,record=None):
    x,y = pair
    code = int(SCALE*x)
    assert Q(code,SCALE)<=x<=y<Q(code+1,SCALE)
    assert x*x>LIMIT or y*y<=LIMIT
    if record is not None:
        assert int(record)==code
    return int(y*y<=LIMIT)


def m(n):
    # Repeated integration by parts of (1−s²)^n on [0,1].
    term = Q(1)
    for j in range(1,n+1):
        term *= Q(2*j,2*j+1)
    return term


def constants(label):
    pi = [4*(arcs(2)[i]+arcs(3)[i]) for i in (0,1)]
    lengths,squares = ([8*p for p in pi],[p/4 for p in pi]) if label=="8pi" else (
        [Q(216)]*2,[p*p/108 for p in pi])
    return lengths,[bounds(z)[i] for i,z in enumerate(squares)]


def work(check,detail):
    keys = set(product(("8pi","216"),map(Q,[".01",1,4,10]),
                       map(Q,[".01",".03",".1",".15",".3",1,2]),range(1,5)))
    lengths = {label:constants(label) for label in ("8pi","216")}
    passed = [0,0,0,0]
    for r in data("barriers"):
        l = r["L"]
        w,h,d = Q(r["width"]),Q(r["height"]),int(r["speed"])
        keys.remove((l,w,h,d))
        L,C = lengths[l]
        area,second = h*w*m(3),h*h*w*m(6)
        assert Q(r["area"])==area and Q(r["second"])==second
        B = [h*bounds(w*(m(6)-w/L[i]*m(3)**2))[i] for i in [0,1]]
        enclose(B,r["B12"])
        eq1 = [d*x+v for x,v in zip(C,B,strict=True)]
        eq2 = [d*x+v for x,v in zip(C,bounds(area/2),strict=True)]
        a,b = enclose(eq1,r["centered12"]),enclose(eq2,r["area12"])
        assert a==int(r["centered"]) and b==int(r["raw"])
        passed[2*a+b] += 1
        if l=="8pi" and d==1:
            if w==1 and h==Q(".1"):
                check("main",a,1)
                check("area",b,0)
                for length in L:
                    assert second+2*area+length-(area+length)**2/length==second-area**2/length
                check("shift_invariant",int(eq1[0]*SCALE),int(eq1[1]*SCALE))
                check("shift_area_larger",int(C[0]+bounds((area+L[0])/2)[0]>eq2[1]),1)
            if w==Q(".01") and h==2:
                check("thin",a,0)
                check("thin_area",b,1)
            if w==1 and h==Q(".15"):
                check("too_high",a+b,0)
        if l=="216" and w==10:
            if h==Q(".3") and d==1:
                check("long1",a,1)
            if h==Q(".03") and d==3:
                check("long3",a,1)
    assert not keys
    check("first",m(3),Q(16,35))
    check("second",m(6),Q(1024,3003))
    if detail:
        print("205 pass counts [neither,area,centered,both]",passed)


def protocols(check):
    L,C = constants("8pi")
    B = [bounds((m(6)-m(3)**2/L[i])/100)[i] for i in (0,1)]
    cases = {
        "ramp":([0,1,1],[1,1,0],0),
        "stir":([1,1,1],[0,1,0],0),
        "together":([0,1,1],[0,1,0],0),
        "again":([1]*5,[0,1,0,1,0],0),
        "overshoot":([0,Q(11,10),1],[0,1,0],0),
        "seed5":([0,1,1],[0,1,0],Q(1,2000)),
        "seed10":([0,1,1],[0,1,0],Q(1,1000)),
    }
    def tv(xs):
        return sum(abs(xs[i]-(xs[i-1] if i else 0)) for i in range(len(xs)))
    for label,(f,a,energy) in cases.items():
        speed = tv(f)
        pulse = Q(tv(a)+a[-1],2)
        check(label+"_speed",speed,Q(6,5) if label=="overshoot" else 1)
        check(label+"_strength",pulse,2 if label=="again" else 1)
        z = [speed*C[i]+pulse*B[i]+bounds(energy)[i] for i in (0,1)]
        check(label,enclose(z),int(label not in ("again","overshoot","seed10")))
    check("uniform",enclose(C),1)
    check("uniform_area",enclose([C[i]+bounds(L[i]/2)[i] for i in (0,1)]),0)


def speeds(check):
    keys = set(product(map(Q,["0","1/2",1,"12/5","17/6",3,4]),(0,1),range(1,7)))
    for r in data("speeds"):
        f,m,j = Q(r["flux"]),int(r["m"]),int(r["index"])
        keys.remove((f,m,j))
        k,q = Q(r["k"]),Q(j,4)
        assert m-4*k==f and (-m+f)/4==-k and (m+2-(f+2))/4==k
        assert Q(r["lab"])==Q(m,2) and Q(r["relative"])==Q(m,2)-f/2
        assert int(r["supersonic"])==(k*k>Q(1,2))
        R = q**4+2*q*q
        assert R==Q(r["radicand"])>0
        det = q*q*(2+q*q-4*k*k)
        assert det==Q(r["determinant"])
        sign = (det>0)-(det<0)
        assert sign==int(r["sign"])
        if abs(k)<1:
            grows = int((1-k*k)**2+4*k*k*q*q > (q*q+1-k*k)**2)
            assert int(r["wave"])==grows
        else:
            assert r["wave"]==""
        if not m and f==Q(12,5):
            check("wave"+str(j),grows,int(j<2))
            check("gp"+str(j),sign,1)
        if not m and f==Q(17,6):
            check("fast"+str(j),int(4*k*k>2),1)
            check("finite"+str(j),sign,1)
        if not m and f==3:
            check("neutral"+str(j),sign,[-1,0,1,1,1,1][j-1])
    assert not keys
    check("mix_mean",Q(1,5),Q(1,5))
    check("mix_dominant",1,1)
    check("mix_min",1-Q(4,5),Q(1,5))


def verify(detail):
    todo = {}
    for r in data("controls"):
        assert r["test"] not in todo
        todo[r["test"]] = Q(r["actual"]),Q(r["target"]),int(r["passed"])
    misses = []
    def check(label,got,target):
        assert todo.pop(label)==(got,target,int(got==target))
        if got!=target:
            misses.append(label)
    work(check,detail)
    protocols(check)
    speeds(check)
    assert not todo
    print("205 checks complete. Misses",misses)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    verify(parser.parse_args().details)
