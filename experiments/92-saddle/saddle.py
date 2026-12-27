"""Compare delayed slips to a local growing mode. Run with python run.py 92."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
import ctypes as C
from itertools import product
from math import log, sqrt
import os
from pathlib import Path
from typing import NamedTuple

import numpy as np

import chords
import cones
import slips


HERE = Path(__file__).resolve().parent
DECADES = range(4,11)
TIMES = np.arange(4*192+1)/4
Y = np.arange(-52,53)/8
TRIALS = ("id mesh gamma h ratio shift stage iteration length end strength delta seed eps input_error "
          "energy0 charge0 half0 half work defect error max_charge turns192 turns_end "
          "last ambiguous mismatch resolved pos neg bdpos bdneg t_ac t_bd observed "
          "first_change pre_max max_change projection predicted")
PROFILE = "id time channel values"
MEASURES = ("c k phi rate norm field current speed mode phase translation zero growth shape1 shape2")
TRACE = "id time "+MEASURES+" distance discrepancy dip"
FORECASTS = "id anchor_id exponent kind observed anchor integrated half_rate frozen zero empirical tangent"


class Mesh(NamedTuple):
    index: int
    gamma: float
    h: float
    ratio: float
    shift: float
    lo: float
    hi: float
    levels: int

    @property
    def control(self):
        return self.h in (1/64,1/128) and self.ratio==.8 and self.shift==.375

    @property
    def extend(self):
        return self.control and self.h==1/128


def meshes():
    with (HERE/"trials86.csv").open() as f:
        bounds = {(r["stage"],float(r["h"]),float(r["ratio"]),float(r["shift"])):float(r["strength"])
                  for r in csv.DictReader(f) if r["stage"] in ("low","high") and int(r["resolved"])}
    cases = []
    for gamma,h,r,shift in product((.08,.12),(1/256,1/128,1/64,1/32),(.8,.4),(.375,.875)):
        if h==1/256 and (gamma,r,shift)!=(.08,.8,.375):
            continue
        if gamma==.12 and shift==.875:
            continue
        if gamma==.08:
            lo,hi = [bounds[k,h,r,shift] for k in ("low","high")]
            levels = 20
        else:
            lo,hi,levels = 5.15,5.95,38
        cases.append(Mesh(len(cases),gamma,h,r,shift,lo,hi,levels))
    assert len(cases)==19
    return sorted(cases,key=lambda m:m.h**2*m.ratio/(m.levels+17))


def launch(mesh,a):
    job = cones.Job("focus",mesh.h,mesh.ratio,mesh.shift,a)
    return np.roll(cones.launch(job),-round(32/mesh.h))


def longer(s,h):
    n,m = len(s)//2,round(90/h)
    return np.concatenate((s[:n-m],np.full(n,s[n-m]),s[n-m:n+m],np.full(n,s[n+m]),s[n+m:]))


def disturbance(mesh,seed):
    generator = np.random.Generator(np.random.PCG64(seed))
    phase = generator.uniform(0,2*np.pi,12)
    y = (np.arange(round(256/mesh.h))+mesh.shift)*mesh.h-128
    z = sum(np.sin(2*np.pi*j*y/256+p) for j,p in enumerate(phase,1))/sqrt(6)
    assert abs(z.mean())<1e-13 and abs(z.std()-1)<1e-13
    return z


def compile_kernel():
    code = chords.replace_once((HERE/"watch.cpp").read_text(),'#include "ring.cpp"',chords.source())
    watch = chords.compile_source(code,HERE/"watch.so").watch
    i,d,p = C.c_int,C.c_double,C.c_void_p
    watch.argtypes = [i,d,d,d,i,i,i,i,i,i,i,p,p,p,p,p]
    watch.restype = i
    return watch


def cross(a,b):
    return (a.conjugate()*b).imag


def interpolation(event,first):
    points = event[7::2]+1j*event[8::2]
    for j,indices in enumerate(((0,1,2),(0,2,3),(1,2,3),(1,3,0))):
        if (j<2)==first and event[2+j]>0:
            a,b,c = points[list(indices)]
            weights = np.array([cross(b,c),cross(c,a),cross(a,b)])
            times = np.array([0,1,1,0])[list(indices)]
            return event[0]-1+np.dot(weights,times)/weights.sum()
    raise ValueError("Missing positive triangle")


def detect(mesh,n,dt,events,winding):
    steps = events[:,0].astype(int)
    inside = abs((events[:,1]+mesh.shift+.5-n/2)*mesh.h)<=12-mesh.h/2
    window = inside & (steps<=round(192/dt))
    mismatch = 0
    counts = []
    for signs in (events[:,2:4],events[:,4:6]):
        total = np.bincount(steps,weights=signs.sum(axis=1),minlength=len(winding))
        mismatch = max(mismatch,int(abs(total.cumsum()-winding).max()))
        counts.extend(int((signs[window]==s).sum()) for s in (1,-1))
    ac = bd = None
    if counts==[1,0,1,0] and window.sum()==1:
        patch = events[window][0]
        ac,bd = (dt*interpolation(patch,diagonal) for diagonal in (True,False))
    return (int(steps.max(initial=0)),int(events[:,6].sum()),mismatch),(*counts,ac,bd)


def simulate(kernel,mesh,record,stage,a,iteration=0,delta=None,seed=0,eps=0.,fields=()):
    i = 100*mesh.index+len(record["trials"])
    h,dt,gamma = mesh.h,mesh.h*mesh.ratio,mesh.gamma
    s = launch(mesh,a)
    nominal = s
    if stage=="box":
        nominal = s = longer(s,h)
    if stage=="arithmetic":
        s = a*launch(mesh,1.)
    if stage=="noise":
        s = s+eps*disturbance(mesh,seed)
    n = len(s)
    stop = 384 if mesh.extend and stage in ("pair","center") else 192
    end = round(stop/dt)
    frames = len(TIMES) if stage in ("center","pair","box","arithmetic") else 0
    speeds = np.stack((s,*fields))
    winding = np.empty(end+1)
    patches = np.empty((slips.CAP,15))
    ledger = np.empty(6)
    samples = np.empty((frames,2+len(fields),len(Y)),complex)
    arrays = speeds,winding,patches,ledger,samples
    assert all(z.flags.c_contiguous for z in arrays)
    count = kernel(n,h,dt,gamma,end,slips.CAP,round(.25/dt),frames,len(fields),len(Y)//2,
                   round(.125/h),*(z.ctypes.data for z in arrays))
    if count<0 or not np.isfinite(samples).all():
        raise ArithmeticError(("Recording failure",mesh,i,count))
    events = patches[:count]
    record["events"].extend((i,*map(int,row[:7]),*row[7:]) for row in events)
    (last,bad,mismatch),target = detect(mesh,n,dt,events,winding)
    charge = h*(1+gamma*dt/2)*abs(s.sum())
    ok = bad==mismatch==0 and ledger[4]<=1e-6 and abs(ledger[5]-charge)<=1e-6
    t = (target[4]+target[5])/2 if ok and target[4] is not None else None
    values = (i,mesh.index,gamma,h,mesh.ratio,mesh.shift,stage,iteration,round(h*n),stop,
              a,delta,seed,eps,max(abs(s-nominal)),.5*h*np.sum(s*s),charge,*ledger,
              int(winding[round(192/dt)]),int(winding[-1]),last,bad,mismatch,int(ok),
              *target,t,None,None,None,None,None)
    row = dict(zip(TRIALS.split(),values,strict=True))
    record["trials"].append(row)
    if len(record["trials"])%10==0:
        print("Mesh",mesh.index,"completed",len(record["trials"]),stage,flush=True)
    return row,samples


def rms(z):
    return np.sqrt(np.mean(abs(z)**2,axis=1))


def inner(u,v):
    return np.mean((u.conj()*v).real,axis=1)


def cosine(u,v):
    return abs(inner(u,v))/(rms(u)*rms(v))


def rate(k,gamma):
    a2 = 1-3*k*k
    upper = 1+k*k
    lam = (np.sqrt(upper**2+3*a2*a2)-upper)/2
    return (np.sqrt(gamma*gamma+4*lam)-gamma)/2


def fit_center(y,field):
    power = abs(field)**2
    candidates = np.flatnonzero(abs(y)<=4)
    j = candidates[np.argmin(power[:,candidates],axis=1)]
    i = np.arange(len(j))
    left,middle,right = (power[i,j+b] for b in (-1,0,1))
    curvature = left+right-2*middle
    with np.errstate(invalid="ignore",divide="ignore"):
        dx = .5*(left-right)/curvature
        center = y[j]+dx/8
        minimum = middle-.5*curvature*dx**2
        a,b,c = (field[i,j+s] for s in (-1,0,1))
        angle = np.angle(-1j*(b+.5*dx*((c-a)+dx*(c-2*b+a))))
        k = -np.sqrt(.5*minimum)
        good = ((j>candidates[0])&(j<candidates[-1])&(curvature>0)&
                (minimum>0)&(minimum<2/3))
    return tuple(np.where(good,z,np.nan) for z in (center,k,angle))


def diagnostics(mesh,field):
    y = Y+mesh.h*mesh.shift
    local = abs(y)<=6
    u,ut,w = (field[:,i,:] for i in range(3))
    c,k,phi = fit_center(y,u)
    rates = rate(k,mesh.gamma)
    K = k[:,None]
    a = np.sqrt(1-3*K**2)
    z = y[local]-c[:,None]
    T = np.tanh(a*z/sqrt(2))
    S = 1/np.cosh(a*z/sqrt(2))
    E = np.exp(1j*(phi[:,None]+K*z))
    profile = E*(a*T-1j*sqrt(2)*K)
    translation = 1j*K*profile+E*a*a*S*S/sqrt(2)
    spatial = (rates*(rates+mesh.gamma))[:,None]
    ratio = 3*sqrt(2)*K*a/(spatial+1.5*a*a)
    mode = E*S*(ratio*T+1j)
    zero = 1j*np.exp(1j*phi[:,None])*(1/np.cosh(z/sqrt(2)))
    current = (u.conj()*4*(np.roll(u,-1,axis=1)-np.roll(u,1,axis=1))).imag[:,local]
    u,w = u[:,local],w[:,local]
    norm = rms(w)
    with np.errstate(divide="ignore",invalid="ignore"):
        growth = np.full(len(TIMES),np.nan)
        growth[4:-4] = .5*np.log(norm[8:]/norm[:-8])
        proj = [inner(w,field[:,i,:][:,local])/norm**2 for i in range(3,field.shape[1])]
        if not proj:
            proj = [np.full_like(norm,np.nan)]*2
        data = (c,k,phi,rates,norm,rms(u-profile)/rms(u),rms(current-K*(1-K*K)),
                rms(ut[:,local])/rms(u),cosine(w,mode),cosine(w,1j*profile),
                cosine(w,translation),cosine(w,zero),growth,*proj)
    return dict(zip(MEASURES.split(),data,strict=True))


def first_up(time,signal,level):
    if signal[0]>=level:
        return time[0]
    hits = np.flatnonzero(signal>=level)
    if not len(hits):
        return None
    j = hits[0]
    if not np.isfinite(signal[j-1]):
        return None
    return time[j-1]+(time[j]-time[j-1])*(level-signal[j-1])/(signal[j]-signal[j-1])


def project(t0,series,amount,stride=1,tangent=False):
    clock = TIMES[::stride]
    tail = clock>t0
    sub = series[::stride]
    times = np.r_[t0,clock[tail]]
    readings = np.r_[np.interp(t0,clock,sub),sub[tail]]
    if tangent:
        area = np.log(readings/readings[0])
    else:
        area = np.r_[0.,np.cumsum(.5*np.diff(times)*(readings[1:]+readings[:-1]))]
    return first_up(times,area,amount)


def forecasts(mesh,pairs,diag,distances,dips):
    for marker in ("slip",".005",".002",".01","dip25","dip10"):
        def observation(j):
            positive = pairs[j]
            if not positive["resolved"] or not pairs[-j]["resolved"]:
                return None
            if marker=="slip":
                return positive["observed"]
            if marker.startswith("dip"):
                return first_up(TIMES,-dips[j],-int(marker[-2:])/100)
            return first_up(TIMES,distances[j],float(marker))
        anchor,earlier = observation(6),observation(5)
        for j in (7,8,9,10):
            answers = (None,)*6
            if anchor is not None:
                size = (j-6)*log(10)
                rates = diag["rate"]
                local = np.interp(anchor,TIMES,rates)
                answers = (project(anchor,rates,size),project(anchor,rates,size,2),
                           anchor+size/local if local>0 else None,
                           anchor+size/rate(0.,mesh.gamma),
                           anchor+(j-6)*(anchor-earlier) if earlier is not None else None,
                           project(anchor,diag["norm"],size,tangent=True))
            yield (pairs[j]["id"],pairs[6]["id"],j,marker,observation(j),anchor,*answers)


def fmt(z):
    return f"{z:.12g}" if np.isfinite(z) else ""


def packed(values):
    return " ".join(f"{z:.12g}" for z in values)


def record_history(record,index,center,diag,distance,discrepancy,dip):
    for j,t in enumerate(TIMES):
        metrics = [fmt(d[j]) for d in diag.values()]
        pair = [packed([d[m][j] for m in DECADES]) for d in (distance,discrepancy,dip)]
        record["trace"].append((index,t,*metrics,*pair))
        if j%16==0:
            for name,z in zip(("u","ut","va","v1","v2"),center[j]):
                record["profiles"].append((index,t,name,packed(z.view(float))))


def challenges(mesh,run,base,center,fields,pairs,diag,width):
    local = abs(Y+mesh.h*mesh.shift)<=6
    ref = {0:center[:,0,:][:,local],**fields}
    for name,keys in (("box",ref.keys()),("arithmetic",(0,-10,10) if mesh.extend else ())):
        for j in keys:
            delta = pairs[j]["delta"] if j else 0.
            row,target = run(name,base+delta,delta=delta)
            error = abs(target[:,0,:][:,local]-ref[j]).max(axis=1)
            first = np.flatnonzero(error>0)
            row["first_change"] = TIMES[first[0]] if len(first) else None
            row["pre_max"] = error[TIMES<=88].max()
            row["max_change"] = error.max()
    anchor = pairs[6]["observed"]
    for seed,eps,d in product((9201,9202),(-1e-8,1e-8),(-1e-8,0.,1e-8)):
        projection = side = None
        if anchor is not None and anchor>=4:
            z = diag[f"shape{seed-9200}"][round(4*(anchor-4))]
            if np.isfinite(z):
                projection = d+eps*z
                if abs(projection)>100*width:
                    side = int(projection>0)
        row,_ = run("noise",base+d,delta=d,seed=seed,eps=eps)
        row.update(projection=projection,predicted=side)


def study(kernel,mesh):
    record = {k:[] for k in ("trials","events","profiles","trace","forecasts")}
    def run(*args,**kwargs):
        return simulate(kernel,mesh,record,*args,**kwargs)
    def side(row):
        if row["resolved"]:
            return int(row["pos"]>row["neg"])
        return None
    lo,hi = mesh.lo,mesh.hi
    print("Starting",mesh,flush=True)
    guards = [side(run(stage,a)[0]) for stage,a in (("low",lo),("high",hi))]
    if guards!=[0,1]:
        print("Bad bracket",mesh.index,guards,flush=True)
        return record
    for level in range(1,mesh.levels+1):
        mid = (lo+hi)/2
        positive = side(run("bisect",mid,iteration=level)[0])
        if positive is None:
            print("Unresolved bisection",mesh.index,level,flush=True)
            return record
        if positive:
            hi = mid
        else:
            lo = mid
    base = (lo+hi)/2
    directions = [launch(mesh,1.)]
    if mesh.control:
        directions.extend(disturbance(mesh,seed) for seed in (9201,9202))
    row,center = run("center",base,delta=0.,fields=directions)
    diag = diagnostics(mesh,center)
    local = abs(Y+mesh.h*mesh.shift)<=6
    derivative = center[:,2,:][:,local]
    pairs,distance,discrepancy,dip,fields = {},{},{},{},{}
    for j in DECADES:
        delta = 10.**(-j)
        pairs[-j],minus = run("pair",base-delta,delta=-delta)
        pairs[j],plus = run("pair",base+delta,delta=delta)
        left,right = (v[:,0,:][:,local] for v in (minus,plus))
        difference = .5*(right-left)
        distance[j] = rms(difference)
        with np.errstate(divide="ignore",invalid="ignore"):
            discrepancy[j] = rms(difference-delta*derivative)/(delta*diag["norm"])
        dip[j] = abs(right).min(axis=1)
        if mesh.control and j in (6,8,10):
            fields.update({-j:left,j:right})
    record_history(record,row["id"],center,diag,distance,discrepancy,dip)
    record["forecasts"].extend(forecasts(mesh,pairs,diag,distance,dip))
    if mesh.control:
        challenges(mesh,run,base,center,fields,pairs,diag,hi-lo)
    print("Completed mesh",mesh.index,len(record["trials"]),"runs",flush=True)
    return record


def main():
    kernel = compile_kernel()
    with ExitStack() as stack:
        def table(name,header):
            f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            writer = csv.writer(f,lineterminator="\n")
            writer.writerow(header.split())
            return writer
        tables = {"trials":table("trials",TRIALS),"events":table("events",slips.EVENTS),
                  "trace":table("trace",TRACE),"profiles":table("profiles",PROFILE),
                  "forecasts":table("forecasts",FORECASTS)}
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=min(2,int(os.environ.get("WORKERS","2")))))
        for record in pool.map(lambda mesh:study(kernel,mesh),meshes()):
            for name,rows in record.items():
                if name=="trials":
                    rows = [r.values() for r in rows]
                tables[name].writerows(rows)


if __name__=="__main__":
    main()
