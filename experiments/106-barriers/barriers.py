"""Compute energy certificates for saved data. Run python run.py 106."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import groupby
from math import atan2, isqrt, pi, sqrt, tanh
from pathlib import Path


HERE = Path(__file__).resolve().parent
P = F("3.141592653589793")
UNIT = 10**16
EPS = F(1,10**6)
RECORDS = ("study id L width mesh turns resolved h d H edge barrier radial r D "
           "tight weak pass weak_pass radial_pass energy radius direct direct_radial old mid_energy mid_H")
CONTROLS = "kind L m parameter nu t r barrier energy radius turns H tight weak"


def root(q,up=False):
    scaled = q.numerator*UNIT**2
    z = isqrt(scaled//q.denominator)
    return F(z+int(up and z*z*q.denominator<scaled),UNIT)


@lru_cache(None)
def barrier(L,m):
    assert m>=0
    v = P*max(2*m-1,0)/L
    r2 = 2*v*v
    Q = 1-v*v
    r = root(r2,True)
    if r2>=Q:
        return v,None,r,F(0)
    c = v*v/2-3*v**4/4
    lo,hi = r2,Q
    for _ in range(40):
        t = (lo+hi)/2
        small = L*(1-t)**2/4
        large = P*(2*m-1)*v*Q-L*c+root(2*(t-r2))*(Q*(1+r2/t)-(t-r2)/3)
        if large>small:
            hi = t
        else:
            lo = t
    return v,t,r,min(small,large)


def bounds(H,h,d):
    a = 1-(d/h)**2-d*d/2
    assert a>0 and H>=0
    D2 = 2*d*d*H/(a*h)
    D = root(D2,True)
    potential = d*d*(root(H/h,True)/2+D2/32)
    tight = H*max(1+h*h/6,1+(d*d/2+potential)/a)
    weak = H*max(1+h*h/6,(1+potential)/a)
    return D,tight,weak


def data(name):
    with (HERE/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def as_int(x):
    assert x.denominator==1
    return x.numerator


def channels(lines,S):
    # Each stored decimal is an exact rational. Require lossless integer scaling.
    z = {r["channel"]:[as_int(F(x)*S) for x in r["values"].split()] for r in lines}
    return [list(zip(z[k+"r"],z[k+"i"],strict=True)) for k in "uv"]


def ring(u):
    return zip(u,u[1:]+u[:1],strict=True)


def polygon(u,v,S,h):
    # Exact edge integrals with a single common denominator per energy term.
    K = G = V = turns = 0
    a0,b0 = 10**6*S*S,1
    for ((x,y),(a,b)),((p,q),(f,g)) in zip(ring(u),ring(v),strict=True):
        dx,dy = a-x,b-y
        chord = dx*dx+dy*dy
        cross = x*b-y*a
        turns += int(y<=0<b and cross>0)-int(y>0>=b and cross<0)
        if -chord<x*dx+y*dy<0:
            num,den = cross*cross,chord
        else:
            num,den = x*x+y*y,1
        if num*b0<a0*den:
            a0,b0 = num,den
        K += p*p+p*f+f*f+q*q+q*g+g*g
        G += chord
        t = S*S-x*x-y*y
        m = -2*(x*dx+y*dy)
        V += 30*t*t+30*t*m+10*(m*m-2*t*chord)-15*m*chord+6*chord*chord
    energy = h*K/(6*S*S)+G/(2*h*S*S)+h*V/(120*S**4)
    return turns,F(a0,b0*S*S),energy


def previous(u,v,S,h,d,gamma):
    # Recover b = u - d*v + d²/2 (Laplacian(u) + (1-|u|²)u - gamma*v).
    # This reconstructs the ideal stencil at the saved decimals.
    W = 10**6
    step = as_int(d*W)
    drag = as_int(gamma*W)
    dx = as_int(1/h)
    T = 2*W**3*S**3
    cur,old = [],[]
    for i,(point,speed) in enumerate(zip(u,v,strict=True)):
        force = S*S-sum(x*x for x in point)
        now,prev = [],[]
        for j,(x,y) in enumerate(zip(point,speed,strict=True)):
            lap = (u[i-1][j]-2*x+u[(i+1)%len(u)][j])*dx**2
            acc = W*(S*S*lap+force*x)-drag*S*S*y
            now.append(x*(T//S))
            prev.append(now[-1]-(T//(W*S))*step*y+step**2*acc)
        cur.append(now)
        old.append(prev)
    K = G = V = 0
    midpoint,velocity = [],[]
    for (p,q),(b,c) in zip(ring(cur),ring(old),strict=True):
        K += sum((p[k]-b[k])**2 for k in (0,1))
        G += sum((p[k]-q[k])*(b[k]-c[k]) for k in (0,1))
        V += (T*T-sum(x*x for x in p))*(T*T-sum(x*x for x in b))
        midpoint.append(tuple((p[k]+b[k])*step for k in (0,1)))
        velocity.append(tuple(2*W*(p[k]-b[k]) for k in (0,1)))
    H = h*K/(2*d*d*T*T)+G/(2*h*T*T)+h*V/(4*T**4)
    return H,polygon(midpoint,velocity,2*step*T,h)


def summarize(study,row,saved=None):
    if study==72:
        L,width,mesh = 256,"",row["kind"]
        ok = True
    else:
        width = int(row["width"])
        L,mesh = int(row["n"])*width,row["mesh"]
        ok = bool(int(row["resolved"]))
    turns = int(row["turns"])
    h,d = F(row["h"]),F(row["dt"])
    H,edge = F(row["half"])+EPS,F(row["late_edge"])-EPS
    assert 3*d*d<=2*h*h
    D,tight,weak = bounds(H,h,d)
    _,_,r,B = barrier(L,abs(turns))
    radial = barrier(L,0)[-1]
    clear = ok and edge>D/2+EPS
    result = [study,row["id"],L,width,mesh,turns,int(ok),h,d,H,edge,B,radial,r,D,tight,weak,
              int(clear and edge>D/2+r+EPS and tight+EPS<B),
              int(clear and edge>D/2+r+EPS and weak+EPS<B),
              int(clear and tight+EPS<radial)]
    if saved is None:
        return result+[""]*7
    S = 10**36
    u,v = channels(saved,S)
    assert h*len(u)==L
    w,min2,E = polygon(u,v,S,h)
    exact_H,(mid_w,mid_min2,mid_E) = previous(u,v,S,h,d,F(row["gamma"]))
    assert w==turns and abs(E-F(row["energy"]))<EPS and min2>edge**2
    assert abs(exact_H-F(row["half"]))<EPS
    assert mid_E<=tight and mid_E<=weak
    if clear:
        assert mid_w==w and mid_min2>=(edge-D/2)**2
    old = root(F(2))*F(657,1000)
    return result+[E,root(min2),int(min2>(r+EPS)**2 and E+EPS<B),
                   int(min2>EPS**2 and E+EPS<radial),int(min2>EPS**2 and E+EPS<old),mid_E,exact_H]


def dip(L,m):
    nu,t,r,B = barrier(L,m)
    if t is None:
        return
    v = float(nu)
    x = sqrt(2)*v
    Q = 1-v*v
    s = sqrt(1-3*v*v)*tanh(L*sqrt((1-3*v*v)/2)/2)
    angle = atan2(s,x)
    E = 2*pi*m*v*Q-L*(v*v/2-3*v**4/4)+sqrt(2)*(Q*(s-x*angle)-s**3/3)
    if m:
        I = (L+2*sqrt(2)*angle/x)/Q
        E += (2*pi*m-v*Q*I)**2/(2*I)
    assert E+1e-12>=float(B)
    return ["dip",L,m,"",str(nu),str(t),r,B,E,x,m if m else "","","",""]


def controls(cases):
    for L,m in sorted(cases):
        row = dip(L,m)
        if row:
            yield row
    e,ell,m = .01,.5,5
    ramps = (1-e)**2/2+(8/15-e+2*e**3/3-e**5/5)/(1-e)
    _,_,r,B = barrier(256,m)
    for i in range(17):
        x = i/16
        t = x*(1-x)
        V = (1-e*e)**2+4*e*e*(1-e*e)*t+6*e**4*t*t
        E = ramps+ell*V/4+(2*pi*m)**2*e*e*(1-x)**2/(2*ell)
        winding = m if i<8 else ("" if i==8 else 0)
        yield ["path",256,m,x,"","",r,B,E,e*abs(1-2*x),winding,"","",""]
    for ratio in (F(2,5),F(4,5),F(9,10)):
        h,A,L = F(1,16),F(1,4),256
        d = ratio*h
        H = L*((1-ratio**2)*A**2/2+d**4*A**4/64)
        _,tight,weak = bounds(H,h,d)
        yield ["alternating",L,0,ratio,"","","","",L*A*A/6,1,0,H,tight,weak]


def emit(writer,header,row):
    assert len(row)==len(header.split())
    writer.writerow([float(x) if isinstance(x,F) else x for x in row])


def main():
    csv.field_size_limit(8_000_000)
    cases = {(L,m) for L in (216,256,288,432,576) for m in range(9)}
    with (HERE/"records.csv").open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(RECORDS.split())
        vertices = groupby(data("final72"),key=lambda r:r["id"])
        count = 0
        for row,(i,saved) in zip(data("trials72"),vertices,strict=True):
            assert row["id"]==i
            emitted = summarize(72,row,saved)
            emit(writer,RECORDS,emitted)
            cases.add((256,abs(emitted[5])))
            count += 1
        assert count==78
        for row in data("trials103"):
            if row["mark"]=="library":
                continue
            emitted = summarize(103,row)
            emit(writer,RECORDS,emitted)
            cases.add((emitted[2],abs(emitted[5])))
            count += 1
        assert count==7566
    with (HERE/"controls.csv").open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(CONTROLS.split())
        for row in controls(cases):
            emit(writer,CONTROLS,row)
    print("106  Wrote",count,"tests of the energy threshold and",len(cases),"dip cases.")


if __name__=="__main__":
    main()
