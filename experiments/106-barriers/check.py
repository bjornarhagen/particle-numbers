"""Audit saved thresholds and controls. No field solver or study driver needed."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import groupby
from math import isclose, isqrt, pi, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
EPS = F("0.000001")
LOW = F("3.141592653589793")


def rows(name):
    with (HERE.parent/name).open() as f:
        yield from csv.DictReader(f)


def close(x,y):
    assert isclose(float(x),float(y),rel_tol=2e-11,abs_tol=2e-11),(x,y)


def sqrt_down(q):
    # Numerator and denominator may already have common factors with 10^16.
    n = isqrt(q.numerator*q.denominator*10**32)//q.denominator
    x = F(n,10**16)
    assert x*x<=q<(x+F(1,10**16))**2
    return x


def sqrt_up(q):
    x = sqrt_down(q)
    return x if x*x==q else x+F(1,10**16)


def pi_check():
    def series(n,k):
        return sum(F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(k))
    # 4 atan(1/5) - atan(1/239) lies in (0,pi/2) and has tangent one.
    q = F(1,5)
    for _ in range(2):
        q = 2*q/(1-q*q)
    assert (q-F(1,239))/(1+q/239)==1
    assert LOW < 16*series(5,16)-4*series(239,5)


def threshold(row):
    L,m = int(row["L"]),int(row["m"])
    nu,t = F(row["nu"]),F(row["t"])
    assert nu==LOW*max(2*m-1,0)/L
    r2,Q = 2*nu*nu,1-nu*nu
    assert r2<t<Q
    assert ((t-r2)/(Q-r2)).denominator==2**40
    a = L*(1-t)**2/4
    s2 = t-r2
    b = nu*(2*m-1)*Q*LOW-L*nu*nu*(2-3*nu*nu)/4
    b += sqrt_down(2*s2)*(3*Q*(t+r2)-s2*t)/(3*t)
    B = min(a,b)
    # Verify the recorded witness directly. Optimality is unnecessary.
    assert abs(a-b)<EPS or min(Q-t,t-r2)<F(1,10**11)
    close(B,row["barrier"])
    close(sqrt_up(r2),row["r"])
    return sqrt_up(r2),B


def integral_dip(L,m,v):
    # Integrate the original energy, including phase, on geometrically spaced cells.
    nodes,weights = np.polynomial.legendre.leggauss(32)
    edges = [0.,.001]
    while edges[-1]<L/2:
        edges.append(min(2*edges[-1],L/2))
    length = np.diff(edges)[:,None]
    x = np.array(edges[:-1])[:,None]+(nodes+1)*length/2
    w = weights*length
    b = 1-3*v*v
    t = np.tanh(np.sqrt(b/2)*x)
    z = np.sqrt(b)*t
    q = 2*v*v+z*z
    velocity = b/np.sqrt(2)*(1-t*t)*z/np.sqrt(q)
    E = np.sum(w*(velocity*velocity/2+(1-q)**2/4))
    return E+(2*pi*m)**2/(2*np.sum(w/q)) if m else E


def path(path_rows,B):
    assert len(path_rows)==17
    a,w = np.polynomial.legendre.leggauss(4)
    ramps = 2*np.dot(w,.495**2/2+(1-(.505+.495*a)**2)**2/4)
    angle = 2*pi*5*np.arange(256)/256
    last = float("inf")
    for i,row in enumerate(path_rows):
        x = i/16
        assert float(row["parameter"])==x
        z = .01*(x+(1-x)*np.exp(1j*angle))
        dz = .01*(1-x)*20j*pi*np.exp(1j*angle)
        E = ramps+.5*np.mean(abs(dz)**2/2+(1-abs(z)**2)**2/4)
        close(E,row["energy"])
        close(B,row["barrier"])
        close(min(abs(z)),row["radius"])
        assert min(abs(z))<float(row["r"]) and E<last and E<float(B)
        last = E
        if i==8:
            assert row["turns"]=="" and min(abs(z))<1e-16
        else:
            turns = round(np.angle(np.roll(z,-1)/z).sum()/(2*pi))
            assert int(row["turns"])==turns==(5 if i<8 else 0)


def upper(H,h,d):
    denominator = 2*h*h-2*d*d-h*h*d*d
    assert denominator>0
    D2 = 4*h*d*d*H/denominator
    V = sqrt_up(H/h)+D2/16
    T = h*h*H/6
    q = h*h*H*d*d/denominator
    return sqrt_up(D2),H+max(T,q*(1+V)),H+max(T,q*(1+V+2/(h*h)))


def alternating(group):
    assert len(group)==3
    for row,ratio in zip(group,(F(2,5),F(4,5),F(9,10)),strict=True):
        h = F(1,16)
        d = h*ratio
        close(row["parameter"],ratio)
        v = .25*(-1.)**np.arange(4096)
        u,b = 1+1j*float(d)*v/2,1-1j*float(d)*v/2
        H = half_step(u,b,float(h),float(d))
        E = energy((u+b)/2,(u-b)/float(d),float(h))
        close(H,row["H"])
        close(E,row["energy"])
        _,tight,weak = upper(F(row["H"]),h,d)
        close(tight,row["tight"])
        close(weak,row["weak"])
        assert E<=float(weak) and (E<=float(tight))==(ratio**2<=F(2,3))


def controls():
    pi_check()
    by = defaultdict(list)
    for row in rows("106-barriers/controls.csv"):
        by[row["kind"]].append(row)
    assert set(by)=={"dip","path","alternating"}
    limits = {}
    for row in by["dip"]:
        L,m = int(row["L"]),int(row["m"])
        assert (L,m) not in limits
        r,B = threshold(row)
        limits[L,m] = r,B
        v = float(F(row["nu"]))
        E = integral_dip(L,m,v)
        close(E,row["energy"])
        close(sqrt(2)*v,row["radius"])
        assert E+1e-10>=float(B)
    path(by["path"],limits[256,5][1])
    alternating(by["alternating"])
    return limits


def half_step(u,b,h,d):
    def step(z):
        return (np.roll(z,-1)-z)/h
    grad = (step(u)*step(b).conj()).real/2
    V = (1-abs(u)**2)*(1-abs(b)**2)/4
    return h*np.sum(abs(u-b)**2/(2*d*d)+grad+V)


def energy(u,v,h):
    du,dv = (np.roll(x,-1)-x for x in (u,v))
    nodes,weights = np.polynomial.legendre.leggauss(3)
    result = np.sum(abs(du)**2)/(2*h)
    for t,w in zip((nodes+1)/2,weights/2):
        result += w*h*np.sum(abs(v+t*dv)**2/2+(1-abs(u+t*du)**2)**2/4)
    return result


def decimals(tokens,S):
    values = []
    with localcontext() as ctx:
        ctx.prec = 100
        for token in tokens:
            x = Decimal(token)*S
            y = int(x)
            assert x==y
            values.append(y)
    return values


def exact_polygon(channels,h):
    # Five-point closed Newton-Cotes quadrature is exact here. Sum all edge
    # samples at denominator 4S, with the endpoint weights joined cyclically.
    S = 10**48
    points = list(zip(*(decimals(channels[key],S) for key in ("ur","ui","vr","vi")),strict=True))
    area = grad = winding = 0
    distance = None
    sq = (4*S)**2
    for p,q in zip(points,points[1:]+points[:1],strict=True):
        x,y = p[:2]
        a,b = q[:2]
        d2 = (a-x)**2+(b-y)**2
        grad += d2
        # Use a different ray from the driver, the positive imaginary axis.
        signed = x*b-y*a
        winding += int(x>=0>a and signed>0)-int(x<0<=a and signed<0)
        if x*x+y*y>x*a+y*b and a*a+b*b>x*a+y*b:
            dist = F(signed*signed,d2)
        else:
            dist = min(x*x+y*y,a*a+b*b)
        distance = dist if distance is None else min(distance,dist)
        for k,weight in enumerate((14,32,12,32)):
            X,Y,V,W = ((4-k)*p[i]+k*q[i] for i in range(4))
            area += weight*((sq-X*X-Y*Y)**2+2*sq*(V*V+W*W))
    return winding,F(distance,S*S),h*area/(360*sq*sq)+grad/(2*h*S*S)


def direct(row,source,saved,B,radial,r):
    h = F(row["h"])
    channels = {s["channel"]:s["values"].split() for s in saved}
    winding,low2,E = exact_polygon(channels,h)
    assert winding==int(row["turns"]) and low2>F(row["edge"])**2
    close(E,row["energy"])
    close(E,source["energy"])
    close(sqrt_down(low2),row["radius"])
    assert int(row["direct"])==(low2>(r+EPS)**2 and E+EPS<B)
    assert int(row["direct_radial"])==(low2>EPS**2 and E+EPS<radial)
    assert int(row["old"])==(low2>EPS**2 and E+EPS<sqrt_down(F(2))*F(657,1000))
    z = {key:np.asarray(t,dtype=float) for key,t in channels.items()}
    u,v = z["ur"]+1j*z["ui"],z["vr"]+1j*z["vi"]
    h,d,gamma = map(float,(row["h"],row["d"],source["gamma"]))
    assert len(u)*h==256
    accel = (np.roll(u,1)+np.roll(u,-1)-2*u)/h**2+(1-abs(u)**2)*u-gamma*v
    b = u-d*v+.5*d*d*accel
    H = half_step(u,b,h,d)
    mid = energy((u+b)/2,(u-b)/d,h)
    close(H,row["mid_H"])
    close(H,source["half"])
    close(mid,row["mid_energy"])
    assert mid<min(float(row[k]) for k in ("tight","weak"))


def check_record(row,source,limits,cases,saved=None):
    old = saved is not None
    L = 256 if old else int(source["width"])*int(source["n"])
    assert int(row["study"])==(72 if old else 103)
    assert row["id"]==source["id"] and int(row["L"])==L
    assert row["mesh"]==(source["kind"] if old else source["mesh"])
    assert row["width"]==("" if old else source["width"])
    assert row["turns"]==source["turns"]
    m = abs(int(row["turns"]))
    if 3*(LOW*max(2*m-1,0)/L)**2<1:
        cases.add((L,m))
        r,B = limits[L,m]
    else:
        r,B = sqrt_up(2*(LOW*(2*m-1)/L)**2),F(0)
    radial = limits[L,0][1]
    ok = old or bool(int(source["resolved"]))
    assert int(row["resolved"])==ok
    h,d = F(source["h"]),F(source["dt"])
    assert h==F(row["h"]) and d==F(row["d"]) and 3*d*d<=2*h*h
    H,edge = F(source["half"])+EPS,F(source["late_edge"])-EPS
    D,tight,weak = upper(H,h,d)
    for key,val in zip("H edge barrier radial r D tight weak".split(),
                       (H,edge,B,radial,r,D,tight,weak),strict=True):
        close(row[key],val)
    lower = edge-D/2-EPS
    assert int(row["pass"])==(ok and lower>r and tight+EPS<B)
    assert int(row["weak_pass"])==(ok and lower>r and weak+EPS<B)
    assert int(row["radial_pass"])==(ok and lower>0 and tight+EPS<radial)
    if old:
        direct(row,source,saved,B,radial,r)
    else:
        assert all(row[k]=="" for k in "energy radius direct direct_radial old mid_energy mid_H".split())


def tally(group):
    c = Counter()
    for r in group:
        c["total"] += 1
        for key in ("resolved","pass","weak_pass","radial_pass"):
            c[key] += int(r[key])
        c["rescued"] += int(r["pass"]) and not int(r["radial_pass"])
        c["lost"] += int(r["radial_pass"]) and not int(r["pass"])
    return dict(c)


def summary(old,new):
    print("72 midpoint",tally(old))
    for data in (old,new):
        for k in ("width","mesh","turns"):
            for value in sorted({r[k] for r in data}):
                print(k,value,tally([r for r in data if r[k]==value]))
    print("103 all",tally(new))
    print("103 nonzero",tally([r for r in new if int(r["turns"])]))
    print("103 fine nonzero",tally([r for r in new if r["mesh"]=="fine" and int(r["turns"])]))
    groups = defaultdict(list)
    for r,s in zip(new,active(),strict=True):
        if r["mesh"] not in ("mirror","negative"):
            groups[s["setting"],s["pair"],s["mark"]].append(r)
    assert all(len(q)==4 for q in groups.values())
    diff = [q for q in groups.values() if len({r["turns"] for r in q})>1]
    print("103 differing grids",len(diff),"all protected",sum(all(int(r["pass"]) for r in q) for q in diff))


def active():
    return (r for r in rows("103-neighborhoods/trials.csv") if r["mark"]!="library")


def verify(details=False):
    csv.field_size_limit(8_000_000)
    limits = controls()
    cases = {(L,m) for L in (216,256,288,432,576) for m in range(9)}
    records = rows("106-barriers/records.csv")
    snapshots = groupby(rows("72-slips/final.csv"),key=lambda r:r["id"])
    old,new = [],[]
    for s,(i,saved) in zip(rows("72-slips/trials.csv"),snapshots,strict=True):
        row = next(records)
        assert i==s["id"]
        check_record(row,s,limits,cases,saved)
        old.append(row)
    for row,s in zip(records,active(),strict=True):
        check_record(row,s,limits,cases)
        new.append(row)
    assert cases==limits.keys() and len(old)==78 and len(new)==7488
    if details:
        summary(old,new)
    print("106  Checked",len(limits),"thresholds.",
          f"{sum(int(r['direct']) for r in old)}/78 exact decimal restarts,",
          f"{tally(new)['pass']}/7488 conditional midpoint tests clear the barrier.")
    return old,new


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    verify("--details" in sys.argv)
