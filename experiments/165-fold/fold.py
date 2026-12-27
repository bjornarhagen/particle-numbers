"""Follow the motion of a gain and loss in a bilinear wave. Use python run.py 165."""
import csv
from fractions import Fraction as F
from math import copysign, hypot, sqrt
from pathlib import Path
from typing import NamedTuple

import numpy as np


HERE = Path(__file__).resolve().parent
SWEEP = "id phase slot q positive negative ambiguous"
EVENT = "id index tick bond sign time site jacobian edge dt1 dx1 dt9 dx9"
TANGENT = "id index match repeated dt dx observed_t observed_x motion error"
FIT = ("id exponent first second time_distance space_distance clock_distance "
       "distance geometry min_det max_det relative_fold relative_linear")


class Event(NamedTuple):
    tick: int
    bond: int
    sign: int
    time: float
    site: float
    jacobian: float
    edge: int
    curves: tuple


def det(x,y):
    return x.real*y.imag-y.real*x.imag


def quadratic(a,b,c):
    if a==0:
        return [-c/b] if b else []
    d = b*b-4*a*c
    if d<0:
        return []
    if not d:
        return [-b/(2*a)]
    u = -(b+copysign(sqrt(d),b))/2
    return [u/a,c/u]


def corners(points):
    a,b,c,d = points
    return a,b-a,d-a,c+a-b-d


def roots(tick,j,points,variations):
    a,b,c,d = corners(points)
    for t in quadratic(det(b,d),det(a,d)+det(b,c),det(a,c)):
        if not 0<=t<1:
            continue
        v,dx = a+t*b,c+t*d
        if dx==0:
            continue
        x = -(v/dx).real
        if not 0<=x<1 or abs(v+x*dx)>1e-10:
            continue
        dt = b+x*d
        J = det(dt,dx)
        edge = int(min(t,x,1-t,1-x)<1e-7 or not J or abs(J)<1e-8*abs(dt)*abs(dx))
        slopes = []
        for data in variations:
            p,q,r,s = corners(data)
            z = p+t*q+x*r+t*x*s
            slopes.extend((-det(z,dx)/J,-det(dt,z)/J) if J else ("",""))
        sign = int(J>0)-int(J<0)
        yield Event(tick,j,sign,tick-1+t,j+x,J,edge,tuple(slopes))


def controls():
    for k in (8,16):
        for sign in (1,-1):
            mu = sign*2.0**(-k)
            for length in (1,2):
                values = []
                def value(t,x):
                    if length==1:
                        return t-x+1j*((t-.5)*(x-.5)-mu)
                    return x-.5+1j*(abs(t-1)-mu)
                for t in range(length):
                    pts = value(t,0),value(t+1,0),value(t+1,1),value(t,1)
                    values.extend(roots(t+1,0,pts,[]))
                if mu<0:
                    assert not values
                    continue
                assert len(values)==2 and values[0].sign==-values[1].sign!=0
                for v,w in zip(sorted(values,key=lambda event:event.time),(-1,1),strict=True):
                    t,x = ((.5+w*sqrt(mu),)*2 if length==1 else (1+w*mu,.5))
                    assert abs(v.time-t)<1e-9 and abs(v.site-x)<1e-9


def initial(slot,q,tangent):
    y = (np.arange(128)+.5)/64
    s = np.minimum(y,2-y)
    pulse = s**3*(10-15*s+6*s*s)
    mean = 2*pulse.mean()/9
    gain = 2.2/sqrt(2*(pulse*pulse).mean()/9-mean**2)
    marks = np.zeros(27)
    marks[[0,1,9,16,17,19]] = 1
    marks[slot] = float(q)
    push = gain*(np.kron(marks,pulse)-mean)
    old = 1-1j*(1+.06/80)*push/40
    if tangent:
        derivative = np.zeros((2,len(push)),complex)
        for k,j in enumerate((1,9)):
            derivative[k,128*j:128*(j+1)] = -1j*(1+.06/80)*gain*pulse/40
        return old,derivative
    return old,None


def candidates(u,v):
    lo,hi = 2890,3010
    points = np.array((u[lo:hi],v[lo:hi],v[lo+1:hi+1],u[lo+1:hi+1]))
    x,y = points.real,points.imag
    keep = (x.min(axis=0)<=0)&(x.max(axis=0)>=0)&(y.min(axis=0)<=0)&(y.max(axis=0)>=0)
    for j in np.flatnonzero(keep):
        yield int(lo+j),points[:,j]


def simulate(slot,q):
    tangent = q==1
    b,z0 = initial(slot,q,tangent)
    u = np.ones_like(b)
    if tangent:
        z = np.zeros_like(z0)
    events = []
    for tick in range(1,1941):
        r = 1-u.real*u.real-u.imag*u.imag
        v = ((1.68+r/1600)*u+.16*(np.roll(u,1)+np.roll(u,-1))-.99925*b)/1.00075
        if tangent:
            change = (r*z-2*(u.conj()*z).real*u)/1600
            z1 = (1.68*z+change+.16*(np.roll(z,1,axis=1)+np.roll(z,-1,axis=1))-.99925*z0)/1.00075
        if tick>1780:
            for j,pts in candidates(u,v):
                diff = [(x[j],y[j],y[j+1],x[j+1]) for x,y in zip(z,z1)] if tangent else []
                events.extend(roots(tick,j,pts,diff))
        if tangent:
            z0,z = z,z1
        b,u = u,v
    assert np.isfinite(u).all()
    return sorted(events,key=lambda e:(e.time,e.site))


def signature(events):
    return tuple(sorted(e.sign for e in events))


def distance(x,y):
    return hypot(x.time-y.time,x.site-y.site)


def tangent_rows(i,base,observed,slot,eps):
    match = []
    for p in base:
        options = [(distance(x,p),j) for j,x in enumerate(observed) if x.sign==p.sign]
        match.append(min(options)[1] if options else None)
    for j,(p,m) in enumerate(zip(base,match,strict=True)):
        offset = 0 if slot==1 else 2
        a,b = p.curves[offset:offset+2]
        if a=="" or m is None:
            yield (i,j,m,"","","","","","","")
            continue
        x = observed[m]
        dt,dx = x.time-p.time,x.site-p.site
        t,s = -eps*a,-eps*b
        yield (i,j,m,int(match.count(m)>1),t,s,dt,dx,hypot(dt,dx),hypot(t-dt,s-dx))


def fits(samples):
    anchor = None
    for power,(i,found) in samples.items():
        if signature(found)!=(-1,1,1):
            yield i,power,*(("",)*11)
            continue
        loss, = [e for e in found if e.sign<0]
        gain = min((e for e in found if e.sign>0),key=lambda v:distance(loss,v))
        first,second = sorted((found.index(loss),found.index(gain)))
        a,b = found[first],found[second]
        d = distance(a,b)
        if power==20:
            anchor = d
        steps = abs(a.tick-b.tick)+abs(a.bond-b.bond)
        geometry = ("shared" if steps==0 else
                    ("time_edge" if a.tick!=b.tick else "site_edge") if steps==1 else "other")
        jac = sorted((abs(a.jacobian),abs(b.jacobian)))
        errors = ["",""]
        if power>20 and anchor is not None and d:
            errors = [abs(anchor*2**((20-power)*alpha)/d-1) for alpha in (.5,1)]
        yield i,power,first,second,b.time-a.time,abs(a.site-b.site),b.tick-a.tick,d,geometry,*jac,*errors


def interval(items):
    # Prefer the first departure below one, then choose the closest bracket.
    options = []
    for j in range(80):
        a,b = signature(items[j]),signature(items[j+1])
        if {a,b}=={(1,),(-1,1,1)}:
            options.append(j)
    if not options:
        return None
    first = max((j for j in range(64) if len(items[j])!=3),default=-1)
    best = first if first in options else min(options,key=lambda j:(abs(j+.5-64),j))
    return (F(best,64),F(best+1,64)) if len(items[best])==1 else (F(best+1,64),F(best,64))


def archive(base):
    with (HERE/"trials142.csv").open() as f:
        trial, = [r for r in csv.DictReader(f) if r["case"]=="127Y"]
    assert int(trial["unresolved"])==0 and int(trial["ticks"])==6000
    with (HERE/"patches142.csv").open() as f:
        expected = [(int(r["tick"]),int(r["site"]),int(r["positive"])-int(r["negative"]))
                    for r in csv.DictReader(f) if r["case"]=="127Y" and
                    1780<int(r["tick"])<=1940 and 2890<=int(r["site"])<3010
                    and int(r["positive"])+int(r["negative"])]
    assert sorted(expected)==sorted((e.tick,e.bond,e.sign) for e in base)


def write(path,header,rows):
    with (HERE/(path+".csv")).open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        for r in rows:
            assert len(r)==len(header.split())
            writer.writerow(r)


def main():
    controls()
    summary,events,motion = [],[],[]
    def run(label,slot,q):
        idx = len(summary)
        data = simulate(slot,q)
        signs = signature(data)
        summary.append((idx,label,slot,q,signs.count(1),signs.count(-1),sum(v.edge for v in data)))
        for j,v in enumerate(data):
            events.append((idx,j,*v[:-1],*(v.curves or ("",)*4)))
        return idx,data
    coarse = [run("sweep",1,F(j,64))[1] for j in range(81)]
    base = coarse[64]
    archive(base)
    for slot in (1,9):
        for power in (10,16,18):
            eps = F(1,1<<power)
            i,data = run("tangent",slot,1-eps)
            motion.extend(tangent_rows(i,base,data,slot,float(eps)))
    pair = interval(coarse)
    probes = {}
    if pair is not None:
        one,three = pair
        print("coarse bracket",one,three,flush=True)
        for _ in range(28):
            q = (one+three)/2
            _,data = run("bisect",1,q)
            if signature(data)==(1,):
                one = q
            elif signature(data)==(-1,1,1):
                three = q
            else:
                break
        else:
            center = (one+three)/2
            sign = 1 if one<three else -1
            print("numerical threshold",float(center),flush=True)
            for power in range(14,27,2):
                probes[power] = run("fit",1,center+F(sign,2**power))
            run("opposite",1,center-F(sign,2**26))
    write("sweep",SWEEP,summary)
    write("events",EVENT,events)
    write("tangent",TANGENT,motion)
    write("fits",FIT,fits(probes))


if __name__=="__main__":
    main()
