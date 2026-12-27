"""Check the event continuation. Add --replay for a second binary64 calculation."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from math import dist, isclose, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SINGLE,TRIPLE = (1,),(-1,1,1)


def rows(name,source=False):
    path = HERE/(name+".csv")
    if source:
        path = HERE.parent/"142-hidden"/(name+".csv")
        if not path.is_file():
            path = HERE/(name+"142.csv")
    with path.open() as stream:
        return list(csv.DictReader(stream))


def determinant(p,q):
    return p[0]*q[1]-p[1]*q[0]


def local(data):
    # Eliminate time first and solve the remaining polynomial in position.
    A = data[0,0]
    B = data[1,0]-A
    C = data[0,1]-A
    D = data[1,1]-data[1,0]-C
    poly = [determinant(A,B),determinant(A,D)+determinant(C,B),determinant(C,D)]
    for root in np.polynomial.polynomial.polyroots(poly):
        x = float(root.real)
        if abs(root.imag)>1e-10 or not 0<=x<1:
            continue
        start,dt = A+x*C,B+x*D
        if dt@dt==0:
            continue
        t = -(start@dt)/(dt@dt)
        if not 0<=t<1 or np.linalg.norm(start+t*dt)>1e-10:
            continue
        mat = np.column_stack((dt,C+t*D))
        yield t,x,float(np.linalg.det(mat)),mat


def controls():
    for mu in (2**-8,2**-16,-2**-8,-2**-16):
        inside = [[[t-x,(t-.5)*(x-.5)-mu] for x in (0,1)] for t in (0,1)]
        edge = [[[[x-.5,abs(t-1)-mu] for x in (0,1)] for t in (s,s+1)] for s in (0,1)]
        for cells in ([inside],edge):
            hits = sorted((i+t,x,J) for i,s in enumerate(cells) for t,x,J,_ in local(np.array(s)))
            if mu<0:
                assert not hits
            else:
                assert len(hits)==2 and hits[0][-1]*hits[1][-1]<0
                for (t,x,_),v in zip(hits,(-1,1),strict=True):
                    target = ((.5+v*sqrt(mu),)*2 if len(cells)==1 else (1+v*mu,.5))
                    assert max(abs(t-target[0]),abs(x-target[1]))<1e-9


def initial(slot,q):
    a = [min(2*i+1,255-2*i) for i in range(128)]
    pulse = [v**3*(10*128**2-15*128*v+6*v**2) for v in a]
    mean = F(sum(pulse),576)
    V = F(sum(v*v for v in pulse),576)-mean**2
    coefficient = -float(F(11*4003,5*160000))/sqrt(float(V))
    b = np.zeros((2,27*128))
    b[0,:] = 1
    b[1,:] = -coefficient*float(mean)
    tangent = np.zeros((2,2,27*128))
    for i in (0,1,9,16,17,19):
        indexes = slice(128*i,128*(i+1))
        b[1,indexes] += coefficient*float(q if i==slot else 1)*np.array(pulse)
        if i in (1,9):
            tangent[int(i==9),1,indexes] = coefficient*np.array(pulse)
    return b,tangent


def advance(b,u,force):
    neighbors = np.roll(u,1,axis=-1)+np.roll(u,-1,axis=-1)
    return (13440*u+1280*neighbors-7994*b+5*force)/8006


def replay(q,slot):
    b,w = initial(slot,q)
    u = np.zeros_like(b)
    u[0,:] = 1
    z = np.zeros_like(w)
    answer = []
    for tick in range(1,1941):
        factor = 1-(u*u).sum(axis=0)
        v = advance(b,u,u*factor)
        if q==1:
            d = advance(w,z,z*factor-2*(z*u).sum(axis=1)[:,None,:]*u)
        if tick>1780:
            pair = np.stack((u[:,2890:3011],v[:,2890:3011]))
            lo = pair.min(axis=0)
            hi = pair.max(axis=0)
            mask = (np.minimum(lo[:,:-1],lo[:,1:])<=0)&(np.maximum(hi[:,:-1],hi[:,1:])>=0)
            for idx in np.flatnonzero(mask.all(axis=0)):
                bond = 2890+idx
                data = pair[:,:,idx:idx+2].transpose(0,2,1)
                for t,x,J,mat in local(data):
                    slopes = []
                    if q==1:
                        dz = (1-t)*z[:,:,bond:bond+2]+t*d[:,:,bond:bond+2]
                        for change in (1-x)*dz[:,:,0]+x*dz[:,:,1]:
                            slopes.extend(np.linalg.solve(mat,-change))
                    answer.append((tick-1+t,bond+x,J,slopes))
        b,u = u,v
        if q==1:
            w,z = z,d
    assert np.isfinite(u).all()
    return sorted(answer)


def point(row):
    return float(row["time"]),float(row["site"])


def signs(hits):
    return tuple(sorted(int(q["sign"]) for q in hits))


def same(a,b):
    return isclose(float(a),float(b),rel_tol=1e-8,abs_tol=1e-10)


def archive(base):
    reference = Counter()
    trial, = [q for q in rows("trials",True) if q["case"]=="127Y"]
    assert int(trial["safe_bits"])>=80 and trial["ticks"]=="6000" and trial["unresolved"]=="0"
    for q in rows("patches",True):
        tick,site = int(q["tick"]),int(q["site"])
        if q["case"]=="127Y" and 1780<tick<=1940 and 2890<=site<3010:
            reference[tick,site,1] += int(q["positive"])
            reference[tick,site,-1] += int(q["negative"])
    assert reference==Counter((int(r["tick"]),int(r["bond"]),int(r["sign"])) for r in base)
    assert [(int(r["tick"]),int(r["sign"])) for r in base]==[(1840,1),(1855,-1),(1868,1)]


def trajectories(full):
    events = defaultdict(list)
    for r in rows("events"):
        i = int(r["id"])
        group = events[i]
        assert len(group)==int(r["index"])
        t,j = point(r)
        assert int(r["tick"])-1<=t<int(r["tick"]) and 1780<=t<1940
        assert int(r["bond"])<=j<int(r["bond"])+1 and 2890<=j<3010
        assert int(r["sign"])==np.sign(float(r["jacobian"]))
        assert int(r["edge"]) in (0,1)
        assert not group or point(group[-1])<point(r)
        group.append(r)
    records = rows("sweep")
    assert all(0<=i<len(records) for i in events)
    unstable = []
    for i,r in enumerate(records):
        found = events[i]
        assert int(r["id"])==i
        s = signs(found)
        assert int(r["positive"])==s.count(1) and int(r["negative"])==s.count(-1)
        assert int(r["ambiguous"])==sum(int(z["edge"]) for z in found)
        q = F(r["q"])
        for v in found:
            assert all(bool(v[k])==(q==1) for k in ("dt1","dx1","dt9","dx9"))
        if full:
            alt = replay(q,int(r["slot"]))
            if i%20==0:
                print("165 replay",i,"of",len(records),flush=True)
            differs = len(found)!=len(alt)
            for item,(t,j,J,grad) in zip(found,alt):
                differs |= dist(point(item),(t,j))>1e-3 or np.sign(J)!=int(item["sign"])
                differs |= abs(J-float(item["jacobian"]))>1e-7
                if q==1:
                    for name,v in zip(("dt1","dx1","dt9","dx9"),grad,strict=True):
                        assert isclose(v,float(item[name]),rel_tol=1e-5,abs_tol=1e-8)
            if differs:
                if r["phase"]=="bisect":
                    unstable.append(q)
                else:
                    raise AssertionError(("replay",i,r["phase"],q,found,alt))
    if full:
        print("sensitive bisection points",unstable)
    archive(events[64])
    return events,records


def check_tangents(data,records,details):
    table = iter(rows("tangent"))
    base = data[64]
    for i in range(81,87):
        slot = 1 if i<=83 else 9
        power = (10,16,18)[(i-81)%3]
        eps = F(1,2**power)
        r = records[i]
        assert (r["phase"],int(r["slot"]),F(r["q"]))==("tangent",slot,1-eps)
        trial = data[i]
        chosen = []
        for p in base:
            neighbors = [j for j,v in enumerate(trial) if v["sign"]==p["sign"]]
            chosen.append(min(neighbors,key=lambda j:dist(point(p),point(trial[j]))) if neighbors else None)
        for j,(p,match) in enumerate(zip(base,chosen,strict=True)):
            z = next(table)
            assert (int(z["id"]),int(z["index"]))==(i,j)
            if match is None:
                assert all(not z[key] for key in z if key not in ("id","index"))
                continue
            assert int(z["match"])==match and int(z["repeated"])==(chosen.count(match)>1)
            dt,dx = [-float(eps)*float(p[name+str(slot)]) for name in ("dt","dx")]
            v = trial[match]
            t,x = point(p)
            a,b = point(v)
            real = dist((t,x),(a,b))
            error = dist((a-t,b-x),(dt,dx))
            names = "dt dx observed_t observed_x motion error"
            assert all(same(z[key],value) for key,value in zip(names.split(),(dt,dx,a-t,b-x,real,error)))
            if details:
                print("motion",slot,power,j,"actual",real,"linear error",error)
    assert next(table,None) is None


def bracket(data,records,details):
    for j in range(81):
        r = records[j]
        assert (r["phase"],int(r["slot"]),F(r["q"]))==("sweep",1,F(j,64))
    first = next((i for i in range(63,-1,-1) if len(data[i])!=3),None)
    choices = [i for i in range(80) if {signs(data[i]),signs(data[i+1])}=={SINGLE,TRIPLE}]
    if details:
        print("first departure",first,"choices",choices)
    if not choices:
        assert len(records)==87
        return {}
    j = first if first in choices else min(choices,key=lambda i:(min(abs(i-64),abs(i-63)),i))
    left,right = F(j,64),F(j+1,64)
    at_left = signs(data[j])
    for i in range(87,115):
        r = records[i]
        assert r["phase"]=="bisect" and int(r["slot"])==1
        q = F(r["q"])
        assert q==(left+right)/2
        kind = signs(data[i])
        if kind not in (SINGLE,TRIPLE):
            assert len(records)==i+1
            return {}
        if kind==at_left:
            left = q
        else:
            right = q
    assert len(records)==123 and right-left==F(1,2**34)
    center = (left+right)/2
    if details:
        print("bracket",float(left),float(right))
    direction = 1 if at_left==SINGLE else -1
    probes = {}
    for i in range(115,123):
        z = records[i]
        assert int(z["slot"])==1
        if i==122:
            assert z["phase"]=="opposite" and F(z["q"])==center-F(direction,2**26)
            if details:
                print("other side",signs(data[i]))
        else:
            power = 14+2*(i-115)
            assert z["phase"]=="fit" and F(z["q"])==center+F(direction,2**power)
            probes[i] = power
    return probes



def model(data,probes,details):
    rows_fit = rows("fits")
    anchor = None
    ratios = {}
    errors = []
    for z,(i,power) in zip(rows_fit,probes.items(),strict=True):
        assert (int(z["id"]),int(z["exponent"]))==(i,power)
        trial = data[i]
        if signs(trial)!=TRIPLE:
            assert all(not v for key,v in z.items() if key not in ("id","exponent"))
            continue
        candidates = [(dist(point(x),point(y)),left,right)
                      for left,x in enumerate(trial)
                      for right,y in enumerate(trial) if left<right and x["sign"]!=y["sign"]]
        d,left,right = min(candidates)
        assert (int(z["first"]),int(z["second"]))==(left,right)
        a,b = trial[left],trial[right]
        t,x = point(a)
        u,y = point(b)
        dt = int(b["tick"])-int(a["tick"])
        dx = abs(int(b["bond"])-int(a["bond"]))
        geometry = {(0,0):"shared",(1,0):"time_edge",(0,1):"site_edge"}.get((dt,dx),"other")
        assert z["geometry"]==geometry
        lo,hi = sorted(abs(float(v["jacobian"])) for v in (a,b))
        ratios[power] = lo,hi
        names = "time_distance space_distance clock_distance distance min_det max_det"
        assert all(same(z[key],number) for key,number in zip(names.split(),(u-t,abs(y-x),dt,d,lo,hi)))
        if power==20:
            anchor = d
        if power>20 and anchor is not None and d:
            factor = 2**(power-20)
            pred = (abs(anchor/d/sqrt(factor)-1),abs(anchor/d/factor-1))
            assert same(z["relative_fold"],pred[0]) and same(z["relative_linear"],pred[1])
            errors.append(pred)
        else:
            assert not z["relative_fold"] and not z["relative_linear"]
    if details:
        if len(errors)==3:
            print("fold, linear errors",*[sum(vals) for vals in zip(*errors)])
        if 22 in ratios and 26 in ratios:
            print("determinant ratios",*[x/y for x,y in zip(ratios[26],ratios[22]) if y])


def verify(replay=False,details=False):
    controls()
    data,records = trajectories(replay)
    check_tangents(data,records,details)
    probes = bracket(data,records,details)
    model(data,probes,details)
    print("165 signed grid events and local predictions checked")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify("--replay" in sys.argv,"--details" in sys.argv)
